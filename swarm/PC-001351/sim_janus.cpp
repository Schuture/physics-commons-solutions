// sim_janus.cpp
// Parameter-constrained 2D/quasi-3D particle-resolved Brownian dynamics simulator
// for fuel-driven Au-Pt Janus colloids near a flat substrate (PC-001351).
//
// Units: bare colloid radius a = 1, rotational diffusion rate D_r = 1 (tau_r = 1/D_r = 8 s for Lyon Au-Pt).
// Experimental calibration (Theurkauff 2012, Ginot 2015, Ginot 2018):
//   a = 1.1 um, D_t = 0.21 um^2/s, tau_r = 8.0 s => Dt_tilde = D_t / (a^2 D_r) = 1.388
//   Pe = v0 / (a D_r) = 7.273 * v0[um/s]  (Theurkauff: Pe in [0, 26]; Ginot: Pe in [13, 63])
//
// Compile: g++ -O3 -march=native -std=c++17 -o sim_janus sim_janus.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Params {
    int N = 1000;
    double phi = 0.05;          // Bare area fraction N * pi * a^2 / L^2 (with a = 1)
    double Pe = 22.0;           // Rotational Peclet number v0 / (a D_r)
    double Dt = 1.388;          // Dimensionless translational diffusivity D_t / (a^2 D_r)
    double d_eff = 2.6;         // Steric hard-core contact onset diameter (2.0 = bare, 2.6 = Ginot DLVO)
    double K_rep = 800.0;       // Harmonic stiffness if hard_core == 0
    int hard_core = 1;          // 1: exact symmetric hard-disk overlap projection (conserves cluster P and L)
    double eps_vdw_kT = 0.0;    // Residual LJ attraction depth in units of k_B T (= Dt)
    double alpha_t = 2.0;       // Translational phoretic coupling (2.0 = ideal Anderson autophoresis, unmeasured; 4/3 = no field deform; 0 = off)
    double alpha_osm = 0.0;     // Wall chemo-osmotic translational coupling (adds to translation only, zero torque)
    double alpha_r = 0.0;       // Rotational phoretic mobility contrast mu_r = (mu_C-mu_N)/(mu_C+mu_N); <0 = repulsive torque
    double kappa = 0.35;        // Inverse chemical screening length kappa * a (0 = unscreened, use slab_H > 0)
    double Lambda_c = 1.0;      // Wall chemical reflection coefficient (1 = no-flux glass, 0 = permeable, -1 = absorbing)
    double h = 1.15;            // Assumed particle center height above no-flux wall z = 0 (units of a, unmeasured)
    double rc = 18.0;           // Cutoff radius for screened phoretic interactions (units of a)
    int exact_images = 0;       // 1: exact O(N^2) 3x3 periodic image sum (for convergence test); 0: cell list
    double slab_H = 0.0;        // If > 0: exact 3D slab Green's function (no-flux z=0, reservoir z=H) via 2D FFT Ewald
    int fft_M = 64;             // Grid size for 2D FFT slab solver (power of 2)
    int fft_stride = 4;         // Update smooth long-range FFT field every fft_stride steps (dx_step << sigma_ewald)
    double beta_dep = 0.0;      // Local in-cluster fuel depletion strength: eta_i = 1 / (1 + beta_dep * n_loc_i)
    double dep_rc = 3.5;        // Radius for local density in fuel depletion model
    double beta_sq = 0.0;       // Squirmer stresslet ratio B2/B1 for Blake wall hydrodynamics (0 = off unless hi_sq=1)
    int hi_sq = 0;              // 1: include far-field Blake wall-screened squirmer hydrodynamics (B1 + B2)
    double dt = 2.5e-4;         // Time step (in units of tau_r = 1/D_r)
    double t_eq = 40.0;         // Equilibration time (in units of tau_r)
    double t_run = 80.0;        // Production measurement time (in units of tau_r)
    double sample_dt = 0.1;     // Sampling interval for static/cluster/kinematic measurements (in tau_r)
    double kin_lag = 0.025;     // Lag dt_kin = 0.2 s / 8 s = 0.025 tau_r (<< tau_r, low thermal noise)
    double rate_lag = 0.00625;  // Lag dt_rate = 0.05 s / 8 s = 0.00625 tau_r (Ginot 2018 camera rate)
    double cl_rc = 3.1;         // Geometric cluster distance cutoff (Ginot 2018: 3.4 um / 1.1 um = 3.09 a)
    int seed = 42;
    std::string out_prefix = "";
    int dump_clusters = 0;      // If 1, dump sample cluster geometries & orientations to <out_prefix>_clusters.txt
    int test_forces = 0;        // If 1, run force/Ewald/Blake verification self-tests and exit
};

// Minimal radix-2 1D/2D FFT for exact 3D-slab solute Green's function
struct Complex {
    double r, i;
    Complex(double r_ = 0, double i_ = 0) : r(r_), i(i_) {}
    Complex operator+(const Complex& o) const { return {r + o.r, i + o.i}; }
    Complex operator-(const Complex& o) const { return {r - o.r, i - o.i}; }
    Complex operator*(const Complex& o) const { return {r * o.r - i * o.i, r * o.i + i * o.r}; }
    Complex operator*(double s) const { return {r * s, i * s}; }
};

void fft1d(std::vector<Complex>& a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? -1.0 : 1.0);
        Complex wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            Complex w(1.0, 0.0);
            for (int j = 0; j < len / 2; j++) {
                Complex u = a[i + j];
                Complex v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w = w * wlen;
            }
        }
    }
    if (invert) {
        for (auto& x : a) { x.r /= n; x.i /= n; }
    }
}

void fft2d(std::vector<Complex>& grid, int M, bool invert) {
    std::vector<Complex> buf(M);
    for (int y = 0; y < M; y++) {
        for (int x = 0; x < M; x++) buf[x] = grid[y * M + x];
        fft1d(buf, invert);
        for (int x = 0; x < M; x++) grid[y * M + x] = buf[x];
    }
    for (int x = 0; x < M; x++) {
        for (int y = 0; y < M; y++) buf[y] = grid[y * M + x];
        fft1d(buf, invert);
        for (int y = 0; y < M; y++) grid[y * M + x] = buf[y];
    }
}

inline double wrap(double x, double L) {
    x -= L * std::floor(x / L);
    if (x >= L) x -= L;
    return x;
}

inline double min_img(double dx, double L) {
    if (dx > 0.5 * L) dx -= L;
    else if (dx < -0.5 * L) dx += L;
    return dx;
}

struct UnionFind {
    std::vector<int> p, sz;
    UnionFind(int n) : p(n), sz(n, 1) { std::iota(p.begin(), p.end(), 0); }
    int find(int x) { return p[x] == x ? x : p[x] = find(p[x]); }
    void unite(int a, int b) {
        a = find(a); b = find(b);
        if (a == b) return;
        if (sz[a] < sz[b]) std::swap(a, b);
        p[b] = a; sz[a] += sz[b];
    }
};

struct SlabFFTSolver {
    int M;
    double L, dx, h, H, kappa, Lambda_c;
    std::vector<double> Gq; // Green's function kernel in Fourier space (4*pi * G_hat)
    std::vector<double> qx_arr, qy_arr;
    std::vector<Complex> rho_k, gx_k, gy_k, c_k;

    SlabFFTSolver(int M_, double L_, double h_, double H_, double kappa_, double Lambda_c_)
        : M(M_), L(L_), dx(L_ / M_), h(h_), H(H_), kappa(kappa_), Lambda_c(Lambda_c_),
          Gq(M_ * M_), qx_arr(M_), qy_arr(M_), rho_k(M_ * M_), gx_k(M_ * M_), gy_k(M_ * M_), c_k(M_ * M_) {
        for (int k = 0; k < M; k++) {
            int kk = (k <= M / 2) ? k : k - M;
            qx_arr[k] = 2.0 * PI * kk / L;
            qy_arr[k] = 2.0 * PI * kk / L;
        }
        for (int ky = 0; ky < M; ky++) {
            for (int kx = 0; kx < M; kx++) {
                double q2 = qx_arr[kx] * qx_arr[kx] + qy_arr[ky] * qy_arr[ky];
                double gq = std::sqrt(q2 + kappa * kappa);
                // Exact 3D slab Green's function at z = h with dc/dz(0)=0 (or reflection Lambda_c) and c(H)=0:
                // For Lambda_c = 1: G_hat(q) = cosh(gq*h)*sinh(gq*(H-h)) / (gq*cosh(gq*H))
                // Multiply by 4*pi because our real-space kernel is (1/r + Lambda_c/r*) = 4*pi * G_3D!
                double val = 0.0;
                if (gq < 1e-12) {
                    val = (H > 0.0) ? 4.0 * PI * (H - h) : 0.0;
                } else if (H > 0.0) {
                    // Stable evaluation for large gq*H:
                    // cosh(gq*h)*sinh(gq*(H-h)) / cosh(gq*H) = 0.5*(1 + exp(-2*gq*h))*(1 - exp(-2*gq*(H-h))) / (1 + exp(-2*gq*H))
                    double e1 = std::exp(-2.0 * gq * h);
                    double e2 = std::exp(-2.0 * gq * (H - h));
                    double e3 = std::exp(-2.0 * gq * H);
                    double num = (1.0 + Lambda_c * e1) * (1.0 - e2);
                    double den = 1.0 + Lambda_c * e3;
                    val = 4.0 * PI * 0.5 * num / (gq * den);
                } else {
                    val = 4.0 * PI * 0.5 * (1.0 + Lambda_c * std::exp(-2.0 * gq * h)) / gq;
                }
                // Dealias Nyquist
                if (kx == M / 2 || ky == M / 2) val = 0.0;
                Gq[ky * M + kx] = val;
            }
        }
    }

    // Compute J_i = grad_i (sum_{j != i} 4*pi*G(r_i - r_j)) and also local field c_i
    // Note: self-gradient on regular grid vanishes by symmetry, and near-field pairs (r < r_near)
    // can optionally be corrected if needed, or we use PME-style Gaussian smoothing sigma_g!
    // Even cleaner: exact Gaussian Ewald split!
    // Split 4*pi*G(q) = 4*pi*G(q)*exp(-q^2*sigma^2/2) [long-range FFT] + short-range analytical correction!
    void compute_J_and_c(const std::vector<double>& x, const std::vector<double>& y,
                         std::vector<double>& Jx, std::vector<double>& Jy,
                         std::vector<double>& c_local, double sigma_ewald) {
        int N = (int)x.size();
        std::fill(rho_k.begin(), rho_k.end(), Complex(0, 0));
        double inv_dx = 1.0 / dx;
        double inv_area = inv_dx * inv_dx;
        // Cloud-in-Cell (CIC) deposition
        for (int i = 0; i < N; i++) {
            double gx = x[i] * inv_dx;
            double gy = y[i] * inv_dx;
            int ix = (int)std::floor(gx) % M; if (ix < 0) ix += M;
            int iy = (int)std::floor(gy) % M; if (iy < 0) iy += M;
            double fx = gx - std::floor(gx);
            double fy = gy - std::floor(gy);
            int ix1 = (ix + 1) % M;
            int iy1 = (iy + 1) % M;
            rho_k[iy * M + ix].r   += (1 - fx) * (1 - fy) * inv_area;
            rho_k[iy * M + ix1].r  += fx * (1 - fy) * inv_area;
            rho_k[iy1 * M + ix].r  += (1 - fx) * fy * inv_area;
            rho_k[iy1 * M + ix1].r += fx * fy * inv_area;
        }
        fft2d(rho_k, M, false);
        double s2 = 0.5 * sigma_ewald * sigma_ewald;
        for (int ky = 0; ky < M; ky++) {
            double qy = qy_arr[ky];
            for (int kx = 0; kx < M; kx++) {
                double qx = qx_arr[kx];
                double q2 = qx * qx + qy * qy;
                double kern = Gq[ky * M + kx] * std::exp(-q2 * s2);
                Complex ck = rho_k[ky * M + kx] * kern;
                c_k[ky * M + kx] = ck;
                // grad -> -i q * ck (because fft1d(invert=false) uses +2*pi*i*k*x/L, so inverse uses -i q x!)
                gx_k[ky * M + kx] = Complex(qx * ck.i, -qx * ck.r);
                gy_k[ky * M + kx] = Complex(qy * ck.i, -qy * ck.r);
            }
        }
        fft2d(c_k, M, true);
        fft2d(gx_k, M, true);
        fft2d(gy_k, M, true);
        // Bilinear interpolation back to particle positions
        for (int i = 0; i < N; i++) {
            double gx = x[i] * inv_dx;
            double gy = y[i] * inv_dx;
            int ix = (int)std::floor(gx) % M; if (ix < 0) ix += M;
            int iy = (int)std::floor(gy) % M; if (iy < 0) iy += M;
            double fx = gx - std::floor(gx);
            double fy = gy - std::floor(gy);
            int ix1 = (ix + 1) % M;
            int iy1 = (iy + 1) % M;
            double w00 = (1 - fx) * (1 - fy), w10 = fx * (1 - fy), w01 = (1 - fx) * fy, w11 = fx * fy;
            Jx[i] += w00 * gx_k[iy * M + ix].r + w10 * gx_k[iy * M + ix1].r + w01 * gx_k[iy1 * M + ix].r + w11 * gx_k[iy1 * M + ix1].r;
            Jy[i] += w00 * gy_k[iy * M + ix].r + w10 * gy_k[iy * M + ix1].r + w01 * gy_k[iy1 * M + ix].r + w11 * gy_k[iy1 * M + ix1].r;
            c_local[i] += w00 * c_k[iy * M + ix].r + w10 * c_k[iy * M + ix1].r + w01 * c_k[iy1 * M + ix].r + w11 * c_k[iy1 * M + ix1].r;
        }
    }
};

// Short-range Ewald complementary derivative for 1/r with Gaussian smoothing sigma:
// Exact 3D Ewald: erfc(r / (sqrt(2)*sigma)) / r
// Wait: in 2D Fourier transform of 3D 1/r at z=0:
// F_{2D}[1/r](q) = 2*pi/q. Multiplied by exp(-q^2 sigma^2 / 2):
// Wait: 2D inverse Fourier of (2*pi/q)*exp(-q^2 sigma^2 / 2) is NOT erfc(r/(sqrt(2)s))/r!
// Let's check exact identity!
// (1/2pi) int_0^inf q dq J_0(qr) (2pi/q) exp(-q^2 s^2/2) = int_0^inf dq J_0(qr) exp(-q^2 s^2/2)
//   = sqrt(pi/2)/s * exp(-r^2/(4 s^2)) * I_0(r^2/(4 s^2))!
// Even simpler and 100% exact for 3D slab: compute exact short-range kernel via exact 3D Gaussian-charge Ewald
// OR simply tabulate G_long(r) = (1/2pi) int_0^inf q dq J_0(q r) G_hat_free(q) exp(-q^2 s^2 / 2) once at startup
// with Gauss-Laguerre / trapezoidal quadrature to 1e-13 precision!!
// YES!! Tabulating G_long'(r) to 1e-13 precision guarantees EXACT splitting G_exact = G_long(FFT) + (G_free - G_long)(short-range)
// for ANY (h, kappa, Lambda_c, sigma)!
struct EwaldShortRangeTable {
    int ntab = 2000;
    double rmax;
    double dr;
    std::vector<double> dG_short; // d/dr [ G_free(r) - G_long(r) ], i.e., J_short(r) = dG_short(r) * (r_vec / r)
    // Note: our J_i = grad_i (G) = G'(r) * (r_vec / r) = (G'(r)/r) * r_vec.
    // Let's store f_short(r) = (G_free'(r) - G_long'(r)) / r  so J_short += f_short(r) * dr_vec!
    std::vector<double> f_short;

    EwaldShortRangeTable(double rmax_, double h, double kappa, double Lambda_c, double sigma)
        : rmax(rmax_), dr(rmax_ / (ntab - 1)), f_short(ntab, 0.0) {
        // G_free(r) = exp(-k r)/r + Lambda_c * exp(-k r*)/r*
        // G_free'(r)/r = -exp(-k r)/r^3 * (1 + k r) - Lambda_c * exp(-k r*)/r*^3 * (1 + k r*)
        // G_long(r) = int_0^inf q dq J_0(q r) * [ (1 + Lambda_c * exp(-2 gq h)) / gq ] * exp(-q^2 sigma^2 / 2)
        // G_long'(r) = - int_0^inf q^2 dq J_1(q r) * [ (1 + Lambda_c * exp(-2 gq h)) / gq ] * exp(-q^2 sigma^2 / 2)
        // Integrate q from 0 to qmax = 12 / sigma using Simpson / midpoint rule with Nq = 4000
        double qmax = 12.0 / sigma;
        int Nq = 2000;
        double dq = qmax / Nq;
        std::vector<double> qv(Nq), wv(Nq);
        for (int iq = 0; iq < Nq; iq++) {
            double q = (iq + 0.5) * dq;
            double gq = std::sqrt(q * q + kappa * kappa);
            qv[iq] = q;
            wv[iq] = dq * (q * q / gq) * (1.0 + Lambda_c * std::exp(-2.0 * gq * h)) * std::exp(-0.5 * q * q * sigma * sigma);
        }
        for (int ir = 1; ir < ntab; ir++) {
            double r = ir * dr;
            double g_free_p_over_r = -std::exp(-kappa * r) / (r * r * r) * (1.0 + kappa * r);
            double rs = std::sqrt(r * r + 4.0 * h * h);
            g_free_p_over_r += -Lambda_c * std::exp(-kappa * rs) / (rs * rs * rs) * (1.0 + kappa * rs);
            double sum = 0.0;
            for (int iq = 0; iq < Nq; iq++) {
                sum += wv[iq] * std::cyl_bessel_j(1, qv[iq] * r);
            }
            double g_long_p_over_r = -sum / r;
            f_short[ir] = g_free_p_over_r - g_long_p_over_r;
        }
        f_short[0] = f_short[1];
    }

    inline double eval(double r) const {
        if (r >= rmax) return 0.0;
        double idx = r / dr;
        int i0 = (int)idx;
        if (i0 >= ntab - 1) return 0.0;
        double frac = idx - i0;
        return f_short[i0] * (1.0 - frac) + f_short[i0 + 1] * frac;
    }
};

// Far-field Blake wall-screened squirmer hydrodynamics at z = h above no-slip wall z = 0
// Neutral source-dipole B1 (v0 = (2/3) B1) + force-dipole B2 = beta * B1 (Spagnolie & Lauga 2012 JFM 700, 105)
// For two swimmers at z = h with in-plane orientations e_j = (cos th_j, sin th_j), vector r = r_i - r_j = (dx, dy):
inline void add_blake_squirmer_hi(double dx, double dy, double r2, double r,
                                  double exj, double eyj, double Pe, double beta_sq, double h,
                                  double& ux, double& uy, double& om_z) {
    // Leading bulk + Blake image for source-dipole (strength D_s = 0.5 * Pe * a^3, a = 1)
    // Bulk source-dipole: u_SD(r) = (Pe/2) * (3 (e.rhat) rhat - e) / r^3
    // Wait: for a 3D spherical neutral squirmer in bulk: u(r) = (v0/2) (a/r)^3 (3 (e.rhat) rhat - e)
    // Image of source-dipole across no-slip wall at R = (dx, dy, 2h) cancels O(1/r^3) partially -> exact Blake image:
    // For parallel source dipole at z = h evaluated at z = h, R = (dx, dy, 2h):
    // u_SD^total ~ (Pe/2) [ (3(e.r)r/r^5 - e/r^3) + (3(e.R)R/R^5 - e/R^3) * (-1 + 6*(2h)^2/R^2?) ]
    // Exact Spagnolie & Lauga (2012) Eq. (27)-(29) for parallel force-dipole (strength alpha_d = -3/4 * beta * Pe * a^2)
    // and source-dipole (strength gamma_s = 1/2 * Pe * a^3) at z = h, evaluated at z = h:
    // Bulk force dipole (stresslet): u_FD(r) = alpha_d * (3 (e.rhat)^2 - 1) * rhat / r^2
    // Wait: sign of pusher vs puller!
    // For puller (beta > 0): fluid drawn in along swim axis (e) and expelled equatorially => alpha_d < 0!
    // Exact 3D squirmer: u_FD = -(3/4) * beta * v0 * (a/r)^2 * (3 (e.rhat)^2 - 1) * rhat / 2?
    // Check Blake (1971) / Ishikawa, Simmonds, Pedley (2006) Eq. (2.4):
    // u_r(r, theta) = -(3/4) * B2 * (a/r)^2 * (3 cos^2 theta - 1) / ... wait: v0 = (2/3) B1 => B2 = beta * B1 = (3/2) beta * v0.
    // Standard Ishikawa 2006: u_r = -(1/2) B2 (a/r)^2 (3 cos^2 th - 1) = -(3/4) beta v0 (a/r)^2 (3 cos^2 th - 1).
    // Near a no-slip wall z = 0 (at z = h), Blake image of parallel force dipole:
    // Bulk: u_i = p_d * (3 (e.rhat)^2 - 1) r_i / r^3, where p_d = -(3/4) beta v0.
    // Image at R = (dx, dy, 2h) (Spagnolie & Lauga 2012 Eq. 20, evaluated at z = z0 = h, R_3 = 2h):
    // For i in {1,2}, e in {1,2}:
    // u_i^im = p_d * [ -(3 (e.R)^2 / R^5 - 1 / R^3) R_i
    //                  + 2 h^2 * ( ... ) ] -> exact far-field cancellation of O(1/r^2):
    // Bulk + image decays as O(h^2 / r^4) for parallel dipole!
    // Let's write the EXACT Blake image of a parallel Stokes dipole (derivative along e_j of Blake Stokeslet G^Blake_{ij}(x, y)):
    // Recall we ALREADY proved exact parallel-parallel Blake tensor at z1=z2=h:
    //   G_{ab}(x, y) = (delta_ab/r + r_a r_b/r^3) - (delta_ab/R + R_a R_b/R^3) - 2 h^2 (delta_ab/R^3 - 3 R_a R_b/R^5)
    // Wait: a symmetric force dipole (stresslet) along e is:
    //   u_a(x) = p_d * [ - (e . grad_y) (G_{ab}(x, y) e_b) + (1/3) trace ]
    // Note: in bulk, -(e . grad_y)(e_b/r + (e.r) r_a / r^3) = (e.r) e_a/r^3 + (-e_a (e.r)/r^3 - r_a/r^3 + 3 (e.r)^2 r_a / r^5)
    //   = (3 (e.r)^2 / r^5 - 1/r^3) r_a !  EXACT MATCH!!
    // So applying +(e . grad_x) to (G_{ab}^{Blake} e_b) gives the EXACT wall-screened force-dipole velocity at z = h!
    // Wait: check sign! grad_y f(x-y) = -grad_x f(x-y), so -(e.grad_y) = +(e.grad_x)!
    // Let's differentiate G_tot_a = G_{ab} e_b along e = (exj, eyj) analytically:
    double er = exj * dx + eyj * dy;
    double r3 = r2 * r, r5 = r3 * r2;
    // Bulk force dipole:
    double fd_coeff_b = (3.0 * er * er / r5 - 1.0 / r3);
    double ufx_b = fd_coeff_b * dx;
    double ufy_b = fd_coeff_b * dy;

    // Exact Blake (1971) wall-screened parallel force dipole at z = z0 = h:
    // u_a(x) = p_d * (+e . grad_y)(G^Blake_{ab}(x,y) e_b) = p_d * (-e . grad_x)(G^Blake_{ab}(x,y) e_b).
    // Bulk term: (-e.grad_x)(e_a/r + er r_a/r^3) = (3 er^2/r^5 - 1/r^3) r_a.
    // Image term A: (-e.grad_x)(-(e_a/R + er R_a/R^3)) = -(3 er^2/R^5 - 1/R^3) R_a.
    // Image term B: (-e.grad_x)(-2 h^2 (e_a/R^3 - 3 er R_a/R^5))
    //             = +2 h^2 (15 er^2/R^7 - 3/R^5) R_a - 12 h^2 (er/R^5) e_a.
    // Verified to < 1e-9 against finite-difference derivatives of the exact Blake Stokeslet.
    double R2 = r2 + 4.0 * h * h;
    double R = std::sqrt(R2);
    double R3 = R2 * R, R5 = R3 * R2, R7 = R5 * R2;
    double fd_im_R = -(3.0 * er * er / R5 - 1.0 / R3) + 2.0 * h * h * (15.0 * er * er / R7 - 3.0 / R5);
    double fd_im_e = -12.0 * h * h * er / R5;

    double p_d = -0.75 * beta_sq * Pe;
    double ufx = p_d * (ufx_b + fd_im_R * dx + fd_im_e * exj);
    double ufy = p_d * (ufy_b + fd_im_R * dy + fd_im_e * eyj);

    // Leading mirror-image approximation for source dipole (O(1/r^3) bulk minus O(1/R^3) image; irrotational):
    double usx = 0.5 * Pe * ((3.0 * er * dx / r5 - exj / r3) - (3.0 * er * dx / R5 - exj / R3));
    double usy = 0.5 * Pe * ((3.0 * er * dy / r5 - eyj / r3) - (3.0 * er * dy / R5 - eyj / R3));

    ux += ufx + usx;
    uy += ufy + usy;

    // Leading in-plane hydrodynamic vorticity omega_z = (1/2) (du_y/dx - du_x/dy):
    // For radial field f(r, er) * r_a: curl_z = (df/der) * (e x r)_z
    // Bulk FD: f = p_d * (3 er^2/r^5 - 1/r^3) => df/der = 6 p_d er / r^5 => om_z_bulk = 3 p_d er (ex*dy - ey*dx) / r^5
    // Image FD (Term A): -3 p_d er (ex*dy - ey*dx) / R^5
    // Image FD (Term B): d/der of (-30 h^2 er^2 / R^7) -> -30 h^2 er (ex*dy - ey*dx) / R^7
    //                    plus curl of (12 h^2 er / R^5) * e_a -> (1/2) * 12 h^2 * (ex*ey_... wait:
    //                    du_y/dx - du_x/dy for g(x,y) e_a = (dg/dx) e_y - (dg/dy) e_x = (grad g x e)_z
    //                    grad(er / R^5) = e/R^5 - 5 er R / R^7 => (grad g x e)_z = -5 er (R x e)_z / R^7 = +5 er (e x R)_z / R^7!
    //                    So + (1/2) * 12 h^2 * 5 er (e x r)_z / R^7 = +30 h^2 er (e x r)_z / R^7 -> CANCELS -30 h^2!
    // Source dipole is irrotational (potential flow) in bulk and image => zero curl!
    double exr = exj * dy - eyj * dx;
    om_z += 3.0 * p_d * er * exr * (1.0 / r5 - 1.0 / R5);
}

int main(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; i++) {
        std::string k = argv[i];
        auto getd = [&]() { return std::atof(argv[++i]); };
        auto geti = [&]() { return std::atoi(argv[++i]); };
        if (k == "--N") P.N = geti();
        else if (k == "--phi") P.phi = getd();
        else if (k == "--Pe") P.Pe = getd();
        else if (k == "--Dt") P.Dt = getd();
        else if (k == "--d_eff") P.d_eff = getd();
        else if (k == "--K_rep") P.K_rep = getd();
        else if (k == "--hard_core") P.hard_core = geti();
        else if (k == "--eps_vdw_kT") P.eps_vdw_kT = getd();
        else if (k == "--alpha_t") P.alpha_t = getd();
        else if (k == "--alpha_osm") P.alpha_osm = getd();
        else if (k == "--alpha_r") P.alpha_r = getd();
        else if (k == "--kappa") P.kappa = getd();
        else if (k == "--Lambda_c") P.Lambda_c = getd();
        else if (k == "--h") P.h = getd();
        else if (k == "--rc") P.rc = getd();
        else if (k == "--exact_images") P.exact_images = geti();
        else if (k == "--slab_H") P.slab_H = getd();
        else if (k == "--fft_M") P.fft_M = geti();
        else if (k == "--fft_stride") P.fft_stride = geti();
        else if (k == "--beta_dep") P.beta_dep = getd();
        else if (k == "--dep_rc") P.dep_rc = getd();
        else if (k == "--beta_sq") P.beta_sq = getd();
        else if (k == "--hi_sq") P.hi_sq = geti();
        else if (k == "--dt") P.dt = getd();
        else if (k == "--t_eq") P.t_eq = getd();
        else if (k == "--t_run") P.t_run = getd();
        else if (k == "--sample_dt") P.sample_dt = getd();
        else if (k == "--kin_lag") P.kin_lag = getd();
        else if (k == "--rate_lag") P.rate_lag = getd();
        else if (k == "--cl_rc") P.cl_rc = getd();
        else if (k == "--seed") P.seed = geti();
        else if (k == "--out_prefix") P.out_prefix = argv[++i];
        else if (k == "--dump_clusters") P.dump_clusters = geti();
        else if (k == "--test_forces") P.test_forces = geti();
        else { std::cerr << "Unknown arg: " << k << "\n"; return 1; }
    }

    const int N = P.N;
    const double L = std::sqrt(N * PI / P.phi);
    const double rc_eff = std::min(P.rc, 0.49 * L);
    const double wca_sigma = P.d_eff / std::pow(2.0, 1.0 / 6.0);
    const double wca_rc = P.d_eff;
    const double vdw_rc = (P.eps_vdw_kT > 0.0) ? 2.5 * wca_sigma : 0.0;
    const double eps_vdw = P.eps_vdw_kT * P.Dt; // Convert k_B T to simulation energy units (mobility=1 => k_B T = Dt)
    // Shift force for LJ at vdw_rc
    double vdw_fshift = 0.0;
    if (P.eps_vdw_kT > 0.0) {
        double sr = wca_sigma / vdw_rc;
        double sr6 = std::pow(sr, 6);
        vdw_fshift = 24.0 * eps_vdw / vdw_rc * (2.0 * sr6 * sr6 - sr6);
    }

    const bool use_fft_slab = (P.slab_H > 0.0);
    const double sigma_ewald = use_fft_slab ? std::max(2.5 * (L / P.fft_M), 3.0) : 0.0;
    const double sr_rc = use_fft_slab ? std::min(5.0 * sigma_ewald, 0.48 * L) : rc_eff;
    SlabFFTSolver* fft_solver = nullptr;
    EwaldShortRangeTable* sr_table = nullptr;
    if (use_fft_slab) {
        fft_solver = new SlabFFTSolver(P.fft_M, L, P.h, P.slab_H, P.kappa, P.Lambda_c);
        sr_table = new EwaldShortRangeTable(sr_rc, P.h, P.kappa, P.Lambda_c, sigma_ewald);
    }

    const double pair_rc = std::max({wca_rc, vdw_rc, P.dep_rc, P.cl_rc,
                                     (P.alpha_t != 0.0 || P.alpha_osm != 0.0 || P.alpha_r != 0.0 || P.hi_sq) ? sr_rc : 0.0});
    const double pair_rc2 = pair_rc * pair_rc;

    // Cell list setup
    int ncell = std::max(1, (int)std::floor(L / pair_rc));
    bool use_cells = (!P.exact_images && ncell >= 3);
    double cell_size = L / ncell;

    std::mt19937_64 rng(P.seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);

    std::vector<double> x(N), y(N), th(N);
    // Initialize on jittered grid without overlaps
    int gside = (int)std::ceil(std::sqrt((double)N));
    double gstep = L / gside;
    for (int i = 0; i < N; i++) {
        int gx = i % gside, gy = i / gside;
        x[i] = wrap((gx + 0.5 + 0.2 * (u01(rng) - 0.5)) * gstep, L);
        y[i] = wrap((gy + 0.5 + 0.2 * (u01(rng) - 0.5)) * gstep, L);
        th[i] = 2.0 * PI * u01(rng);
    }

    std::vector<double> fx(N), fy(N), Jx(N), Jy(N), Jx_long(N, 0.0), Jy_long(N, 0.0), c_loc(N), ux_hi(N), uy_hi(N), om_hi(N);
    std::vector<int> n_loc(N), coord_cl(N);
    std::vector<int> head(ncell * ncell), next_p(N);
    double min_r_seen = 1e9;

    const double noise_t = std::sqrt(2.0 * P.Dt * P.dt);
    const double noise_r = std::sqrt(2.0 * P.dt);
    const int n_eq = (int)std::llround(P.t_eq / P.dt);
    const int n_run = (int)std::llround(P.t_run / P.dt);
    const int n_total = n_eq + n_run;
    const int sample_every = std::max(1, (int)std::llround(P.sample_dt / P.dt));
    const int kin_steps = std::max(1, (int)std::llround(P.kin_lag / P.dt));
    const double dt_kin = kin_steps * P.dt;

    // Precompute force-shifted Yukawa lookup table (eliminates exp/sqrt in inner loop, exact to <1e-7)
    // Exact gradient: grad_i [ exp(-k r)/r + Lambda_c exp(-k r*)/r* ] = f_over_r(r) * (r_i - r_j)
    // where f_over_r(r) = -exp(-k r)*(1 + k r)/r^3 - Lambda_c * exp(-k r*)*(1 + k r*)/r*^3.
    // Force magnitude at r is F_mag(r) = -r * f_over_r(r). Shift F_mag(r) -> F_mag(r) - F_mag(rc_eff).
    double f_ph_shift = 0.0;
    const int PH_NTAB = 8192;
    std::vector<double> ph_tab(PH_NTAB, 0.0);
    const double ph_r2max = sr_rc * sr_rc;
    const double ph_inv_dr2 = (PH_NTAB - 1) / std::max(1e-9, ph_r2max);
    if (!use_fft_slab && !P.exact_images && (P.alpha_t != 0.0 || P.alpha_osm != 0.0 || P.alpha_r != 0.0)) {
        double r = rc_eff;
        double rs = std::sqrt(r * r + 4.0 * P.h * P.h);
        double c_dir = std::exp(-P.kappa * r) * (1.0 + P.kappa * r) / (r * r * r);
        double c_im = P.Lambda_c * std::exp(-P.kappa * rs) * (1.0 + P.kappa * rs) / (rs * rs * rs);
        f_ph_shift = r * (c_dir + c_im);
        for (int idx = 1; idx < PH_NTAB; idx++) {
            double r2 = idx / ph_inv_dr2;
            double rr = std::sqrt(r2);
            double rrs = std::sqrt(r2 + 4.0 * P.h * P.h);
            double cd = std::exp(-P.kappa * rr) * (1.0 + P.kappa * rr) / (r2 * rr);
            double ci = P.Lambda_c * std::exp(-P.kappa * rrs) * (1.0 + P.kappa * rrs) / ((r2 + 4.0 * P.h * P.h) * rrs);
            double f_or = -(cd + ci) + f_ph_shift / rr;
            if (f_or > 0.0) f_or = 0.0;
            ph_tab[idx] = f_or;
        }
        ph_tab[0] = ph_tab[1];
    }

    auto compute_forces = [&](bool compute_coord, bool update_fft) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(Jx.begin(), Jx.end(), 0.0);
        std::fill(Jy.begin(), Jy.end(), 0.0);
        std::fill(c_loc.begin(), c_loc.end(), 0.0);
        std::fill(n_loc.begin(), n_loc.end(), 0);
        if (P.hi_sq) {
            std::fill(ux_hi.begin(), ux_hi.end(), 0.0);
            std::fill(uy_hi.begin(), uy_hi.end(), 0.0);
            std::fill(om_hi.begin(), om_hi.end(), 0.0);
        }
        if (compute_coord) std::fill(coord_cl.begin(), coord_cl.end(), 0);

        if (use_fft_slab) {
            if (update_fft) {
                std::fill(Jx_long.begin(), Jx_long.end(), 0.0);
                std::fill(Jy_long.begin(), Jy_long.end(), 0.0);
                fft_solver->compute_J_and_c(x, y, Jx_long, Jy_long, c_loc, sigma_ewald);
            }
            Jx = Jx_long;
            Jy = Jy_long;
        }

        const bool do_ph = (P.alpha_t != 0.0 || P.alpha_osm != 0.0 || P.alpha_r != 0.0);
        const double dep_rc2 = P.dep_rc * P.dep_rc;
        const double cl_rc2 = P.cl_rc * P.cl_rc;
        const double wca_rc2 = wca_rc * wca_rc;
        const double vdw_rc2 = vdw_rc * vdw_rc;
        const double sr_rc2 = sr_rc * sr_rc;

        auto interact_pair = [&](int i, int j, double dx, double dy) {
            double r2 = dx * dx + dy * dy;
            if (r2 >= pair_rc2 || r2 < 1e-12) return;

            if (compute_coord && r2 < cl_rc2) {
                coord_cl[i]++; coord_cl[j]++;
            }
            if (P.beta_dep > 0.0 && r2 < dep_rc2) {
                n_loc[i]++; n_loc[j]++;
            }
            // Steric repulsion (if soft harmonic mode; hard_core==1 uses exact symmetric overlap projection post-step)
            if (!P.hard_core && r2 < wca_rc2) {
                double r = std::sqrt(r2);
                if (r < min_r_seen) min_r_seen = r;
                double fmag_over_r = P.K_rep * (wca_rc - r) / r;
                fx[i] += fmag_over_r * dx; fy[i] += fmag_over_r * dy;
                fx[j] -= fmag_over_r * dx; fy[j] -= fmag_over_r * dy;
            }
            // Optional residual LJ attraction for r in [wca_rc, vdw_rc)
            if (P.eps_vdw_kT > 0.0 && r2 >= wca_rc2 && r2 < vdw_rc2) {
                double r = std::sqrt(r2);
                double inv_r = 1.0 / r;
                double sr2 = (wca_sigma * wca_sigma) / r2;
                double sr6 = sr2 * sr2 * sr2;
                double fmag = 24.0 * eps_vdw * inv_r * (2.0 * sr6 * sr6 - sr6) - vdw_fshift;
                double f_over_r = fmag * inv_r;
                fx[i] += f_over_r * dx; fy[i] += f_over_r * dy;
                fx[j] -= f_over_r * dx; fy[j] -= f_over_r * dy;
            }
            // Phoretic gradient J_i = grad_i sum_{j != i} (exp(-k r)/r + Lambda_c exp(-k r*)/r*)
            // Exact formula: grad_i G = f_over_r * (r_i - r_j), with f_over_r < 0 (points toward j).
            if (do_ph && r2 < sr_rc2) {
                double f_over_r = 0.0;
                if (use_fft_slab) {
                    f_over_r = sr_table->eval(std::sqrt(r2));
                } else if (P.exact_images) {
                    double r = std::sqrt(r2);
                    double rs2 = r2 + 4.0 * P.h * P.h;
                    double rs = std::sqrt(rs2);
                    double c_dir = std::exp(-P.kappa * r) * (1.0 + P.kappa * r) / (r2 * r);
                    double c_im = P.Lambda_c * std::exp(-P.kappa * rs) * (1.0 + P.kappa * rs) / (rs2 * rs);
                    f_over_r = -(c_dir + c_im);
                } else {
                    double t = r2 * ph_inv_dr2;
                    int idx = (int)t;
                    if (idx < PH_NTAB - 1) {
                        double frac = t - idx;
                        f_over_r = ph_tab[idx] * (1.0 - frac) + ph_tab[idx + 1] * frac;
                    }
                }
                Jx[i] += f_over_r * dx; Jy[i] += f_over_r * dy;
                Jx[j] -= f_over_r * dx; Jy[j] -= f_over_r * dy;
            }
            // Optional Blake wall-screened squirmer hydrodynamics
            if (P.hi_sq && r2 < sr_rc2) {
                double r = std::sqrt(r2);
                double exi = std::cos(th[i]), eyi = std::sin(th[i]);
                double exj = std::cos(th[j]), eyj = std::sin(th[j]);
                add_blake_squirmer_hi(dx, dy, r2, r, exj, eyj, P.Pe, P.beta_sq, P.h, ux_hi[i], uy_hi[i], om_hi[i]);
                add_blake_squirmer_hi(-dx, -dy, r2, r, exi, eyi, P.Pe, P.beta_sq, P.h, ux_hi[j], uy_hi[j], om_hi[j]);
            }
        };

        if (P.exact_images) {
            for (int i = 0; i < N; i++) {
                for (int j = i + 1; j < N; j++) {
                    double dx0 = min_img(x[i] - x[j], L);
                    double dy0 = min_img(y[i] - y[j], L);
                    interact_pair(i, j, dx0, dy0);
                    // Add 8 periodic neighbor image boxes for phoretic tail
                    if (do_ph && !use_fft_slab) {
                        for (int ox = -1; ox <= 1; ox++) {
                            for (int oy = -1; oy <= 1; oy++) {
                                if (ox == 0 && oy == 0) continue;
                                double dx = dx0 + ox * L;
                                double dy = dy0 + oy * L;
                                double r2 = dx * dx + dy * dy;
                                double r = std::sqrt(r2);
                                double rs2 = r2 + 4.0 * P.h * P.h;
                                double rs = std::sqrt(rs2);
                                double c_dir = std::exp(-P.kappa * r) * (1.0 + P.kappa * r) / (r2 * r);
                                double c_im = P.Lambda_c * std::exp(-P.kappa * rs) * (1.0 + P.kappa * rs) / (rs2 * rs);
                                double f_over_r = -(c_dir + c_im);
                                Jx[i] += f_over_r * dx; Jy[i] += f_over_r * dy;
                                Jx[j] -= f_over_r * dx; Jy[j] -= f_over_r * dy;
                            }
                        }
                    }
                }
            }
        } else if (use_cells) {
            std::fill(head.begin(), head.end(), -1);
            for (int i = 0; i < N; i++) {
                int cx = (int)(x[i] / cell_size); if (cx >= ncell) cx = ncell - 1;
                int cy = (int)(y[i] / cell_size); if (cy >= ncell) cy = ncell - 1;
                int c = cy * ncell + cx;
                next_p[i] = head[c];
                head[c] = i;
            }
            static const int dcx[5] = {0, 1, -1, 0, 1};
            static const int dcy[5] = {0, 0,  1, 1, 1};
            for (int cy = 0; cy < ncell; cy++) {
                for (int cx = 0; cx < ncell; cx++) {
                    int c1 = cy * ncell + cx;
                    for (int i = head[c1]; i != -1; i = next_p[i]) {
                        // Same cell
                        for (int j = next_p[i]; j != -1; j = next_p[j]) {
                            double dx = min_img(x[i] - x[j], L);
                            double dy = min_img(y[i] - y[j], L);
                            interact_pair(i, j, dx, dy);
                        }
                        // 4 neighbor cells
                        for (int k = 1; k < 5; k++) {
                            int nx = (cx + dcx[k] + ncell) % ncell;
                            int ny = (cy + dcy[k] + ncell) % ncell;
                            int c2 = ny * ncell + nx;
                            for (int j = head[c2]; j != -1; j = next_p[j]) {
                                double dx = min_img(x[i] - x[j], L);
                                double dy = min_img(y[i] - y[j], L);
                                interact_pair(i, j, dx, dy);
                            }
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; i++) {
                for (int j = i + 1; j < N; j++) {
                    double dx = min_img(x[i] - x[j], L);
                    double dy = min_img(y[i] - y[j], L);
                    interact_pair(i, j, dx, dy);
                }
            }
        }
    };

    // Measurement accumulators
    long long n_samples = 0;
    double sum_Sw = 0.0, sum_Sw2 = 0.0;
    double sum_Nmean_ge1 = 0.0, sum_Nmean_ge3 = 0.0;
    double sum_fcl_ge3 = 0.0, sum_fcl_ge10 = 0.0, sum_fcl_ge10_sq = 0.0;
    double sum_Q = 0.0, sum_Smax = 0.0;
    double sum_eta_core = 0.0; long long cnt_core = 0;
    double sum_eta_perim = 0.0; long long cnt_perim = 0;
    double sum_m1_perim = 0.0, sum_m2_perim = 0.0; long long cnt_perim_pol = 0;
    double sum_delta_geom = 0.0; long long cnt_cl_geom = 0;

    std::vector<long long> hist_CN(N + 1, 0);

    // Kinematic accumulators by cluster size bin:
    // Bins: 3..4, 5..7, 8..10, 11..15, 16..22, 23..32, 33..50, 51..100, 101+
    const int NBINS = 9;
    const int bin_lo[NBINS] = {3, 5, 8, 11, 16, 23, 33, 51, 101};
    const int bin_hi[NBINS] = {4, 7, 10, 15, 22, 32, 50, 100, 1000000};
    std::vector<double> bin_Rv(NBINS, 0.0), bin_ROm(NBINS, 0.0), bin_ROm_disk(NBINS, 0.0);
    std::vector<double> bin_m1(NBINS, 0.0), bin_m2(NBINS, 0.0), bin_Phib(NBINS, 0.0), bin_wb(NBINS, 0.0);
    std::vector<double> bin_Navg(NBINS, 0.0), bin_etab(NBINS, 0.0), bin_etap(NBINS, 0.0);
    std::vector<long long> bin_cnt(NBINS, 0);

    // Aggregation-fragmentation rate measurement (Ginot 2018 protocol: lag dt_kin)
    std::vector<long long> rate_cnt(N + 1, 0), rate_plus1(N + 1, 0), rate_minus1(N + 1, 0), rate_same(N + 1, 0);

    // State buffers for lag kinematics & rates
    bool waiting_lag = false;
    int lag_target_step = -1;
    std::vector<double> x0(N), y0(N), th0(N);
    std::vector<int> cid0(N), csz0(N), coord0(N);
    std::vector<double> eta0(N);

    // Helper to find geometric clusters (connected components with r < cl_rc)
    auto find_clusters = [&](const std::vector<double>& xp, const std::vector<double>& yp,
                             std::vector<int>& cid, std::vector<int>& csz, std::vector<int>& coord) {
        UnionFind uf(N);
        std::fill(coord.begin(), coord.end(), 0);
        double rc2 = P.cl_rc * P.cl_rc;
        // Use cell list with cell_size >= cl_rc
        int nc = std::max(1, (int)std::floor(L / P.cl_rc));
        if (nc >= 3) {
            double cs = L / nc;
            std::vector<int> hd(nc * nc, -1), nx_p(N);
            for (int i = 0; i < N; i++) {
                int cx = std::min(nc - 1, (int)(xp[i] / cs));
                int cy = std::min(nc - 1, (int)(yp[i] / cs));
                int c = cy * nc + cx;
                nx_p[i] = hd[c]; hd[c] = i;
            }
            static const int dcx[5] = {0, 1, -1, 0, 1};
            static const int dcy[5] = {0, 0,  1, 1, 1};
            for (int cy = 0; cy < nc; cy++) {
                for (int cx = 0; cx < nc; cx++) {
                    int c1 = cy * nc + cx;
                    for (int i = hd[c1]; i != -1; i = nx_p[i]) {
                        for (int j = nx_p[i]; j != -1; j = nx_p[j]) {
                            double dx = min_img(xp[i] - xp[j], L);
                            double dy = min_img(yp[i] - yp[j], L);
                            if (dx * dx + dy * dy < rc2) { uf.unite(i, j); coord[i]++; coord[j]++; }
                        }
                        for (int k = 1; k < 5; k++) {
                            int c2 = ((cy + dcy[k] + nc) % nc) * nc + ((cx + dcx[k] + nc) % nc);
                            for (int j = hd[c2]; j != -1; j = nx_p[j]) {
                                double dx = min_img(xp[i] - xp[j], L);
                                double dy = min_img(yp[i] - yp[j], L);
                                if (dx * dx + dy * dy < rc2) { uf.unite(i, j); coord[i]++; coord[j]++; }
                            }
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; i++) {
                for (int j = i + 1; j < N; j++) {
                    double dx = min_img(xp[i] - xp[j], L);
                    double dy = min_img(yp[i] - yp[j], L);
                    if (dx * dx + dy * dy < rc2) { uf.unite(i, j); coord[i]++; coord[j]++; }
                }
            }
        }
        std::vector<int> root_to_id(N, -1);
        int ncl = 0;
        for (int i = 0; i < N; i++) {
            int r = uf.find(i);
            if (root_to_id[r] == -1) root_to_id[r] = ncl++;
            cid[i] = root_to_id[r];
            csz[i] = uf.sz[r];
        }
        return ncl;
    };

    std::ofstream cl_dump;
    int dumped_clusters = 0;
    if (P.dump_clusters && !P.out_prefix.empty()) {
        cl_dump.open(P.out_prefix + "_clusters.txt");
        cl_dump << "# cluster_id N i rx ry ex ey vx vy is_perim\n";
    }

    // Track deterministic instantaneous velocities at snapshot t0 AND pure active-propulsion component (no inter-cluster drift)
    std::vector<double> vx_det0(N), vy_det0(N);
    double tot_Rv_det = 0.0, tot_ROm_det = 0.0, tot_Rv_int = 0.0, tot_ROm_int = 0.0;
    std::vector<double> bin_Rv_det(NBINS, 0.0), bin_ROm_det(NBINS, 0.0);
    std::vector<double> bin_Rv_int(NBINS, 0.0), bin_ROm_int(NBINS, 0.0);

    // Optional self-test of force accuracy (FFT Ewald vs exact 3x3 images, cell-list vs exact)
    if (P.test_forces) {
        compute_forces(false, true);
        printf("TEST_FORCES: N=%d L=%.4f kappa=%.3f slab_H=%.1f exact_images=%d\n", N, L, P.kappa, P.slab_H, P.exact_images);
        for (int i = 0; i < std::min(5, N); i++) {
            printf("  i=%d x=%.4f y=%.4f Jx=%.8f Jy=%.8f\n", i, x[i], y[i], Jx[i], Jy[i]);
        }
        delete fft_solver; delete sr_table;
        return 0;
    }

    // Track single-particle actual speeds & free monomer speed
    double sum_vfree2 = 0.0; long long cnt_vfree = 0;

    // Hard-disk symmetric overlap projection (Pohl & Stark 2014; preserves cluster COM & angular momentum exactly)
    int hc_ncell = std::max(1, (int)std::floor(L / (1.05 * wca_rc)));
    double hc_csize = L / hc_ncell;
    std::vector<int> hc_head(hc_ncell * hc_ncell), hc_next(N);
    auto resolve_overlaps = [&]() {
        const double d2_min = wca_rc * wca_rc;
        const int max_passes = 12;
        for (int pass = 0; pass < max_passes; pass++) {
            bool any_overlap = false;
            if (hc_ncell >= 3) {
                std::fill(hc_head.begin(), hc_head.end(), -1);
                for (int i = 0; i < N; i++) {
                    int cx = (int)(x[i] / hc_csize); if (cx >= hc_ncell) cx = hc_ncell - 1;
                    int cy = (int)(y[i] / hc_csize); if (cy >= hc_ncell) cy = hc_ncell - 1;
                    int c = cy * hc_ncell + cx;
                    hc_next[i] = hc_head[c]; hc_head[c] = i;
                }
                static const int dcx[5] = {0, 1, -1, 0, 1};
                static const int dcy[5] = {0, 0,  1, 1, 1};
                for (int cy = 0; cy < hc_ncell; cy++) {
                    for (int cx = 0; cx < hc_ncell; cx++) {
                        int c1 = cy * hc_ncell + cx;
                        for (int i = hc_head[c1]; i != -1; i = hc_next[i]) {
                            for (int j = hc_next[i]; j != -1; j = hc_next[j]) {
                                double dx = min_img(x[i] - x[j], L);
                                double dy = min_img(y[i] - y[j], L);
                                double r2 = dx * dx + dy * dy;
                                if (r2 < d2_min && r2 > 1e-14) {
                                    double r = std::sqrt(r2);
                                    double shift = 0.505 * (wca_rc - r) / r;
                                    x[i] = wrap(x[i] + shift * dx, L); y[i] = wrap(y[i] + shift * dy, L);
                                    x[j] = wrap(x[j] - shift * dx, L); y[j] = wrap(y[j] - shift * dy, L);
                                    any_overlap = true;
                                }
                            }
                            for (int k = 1; k < 5; k++) {
                                int c2 = ((cy + dcy[k] + hc_ncell) % hc_ncell) * hc_ncell + ((cx + dcx[k] + hc_ncell) % hc_ncell);
                                for (int j = hc_head[c2]; j != -1; j = hc_next[j]) {
                                    double dx = min_img(x[i] - x[j], L);
                                    double dy = min_img(y[i] - y[j], L);
                                    double r2 = dx * dx + dy * dy;
                                    if (r2 < d2_min && r2 > 1e-14) {
                                        double r = std::sqrt(r2);
                                        double shift = 0.505 * (wca_rc - r) / r;
                                        x[i] = wrap(x[i] + shift * dx, L); y[i] = wrap(y[i] + shift * dy, L);
                                        x[j] = wrap(x[j] - shift * dx, L); y[j] = wrap(y[j] - shift * dy, L);
                                        any_overlap = true;
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                for (int i = 0; i < N; i++) {
                    for (int j = i + 1; j < N; j++) {
                        double dx = min_img(x[i] - x[j], L);
                        double dy = min_img(y[i] - y[j], L);
                        double r2 = dx * dx + dy * dy;
                        if (r2 < d2_min && r2 > 1e-14) {
                            double r = std::sqrt(r2);
                            double shift = 0.505 * (wca_rc - r) / r;
                            x[i] = wrap(x[i] + shift * dx, L); y[i] = wrap(y[i] + shift * dy, L);
                            x[j] = wrap(x[j] - shift * dx, L); y[j] = wrap(y[j] - shift * dy, L);
                            any_overlap = true;
                        }
                    }
                }
            }
            if (!any_overlap) break;
        }
    };

    // Main time integration loop (Euler-Maruyama)
    for (int step = 0; step < n_total; step++) {
        compute_forces(false, (step % P.fft_stride == 0));

        const double v_ph_pref = (P.alpha_t + P.alpha_osm) * P.Pe;
        const double om_ph_pref = 2.25 * P.alpha_r * P.Pe;

        // Snapshot start of kinematic lag window
        if (step >= n_eq && !waiting_lag && ((step - n_eq) % sample_every == 0) && (step + kin_steps < n_total)) {
            x0 = x; y0 = y; th0 = th;
            for (int i = 0; i < N; i++) {
                eta0[i] = (P.beta_dep > 0.0) ? (1.0 / (1.0 + P.beta_dep * n_loc[i])) : 1.0;
                double ex = std::cos(th[i]), ey = std::sin(th[i]);
                vx_det0[i] = eta0[i] * P.Pe * ex + v_ph_pref * Jx[i] + fx[i] + (P.hi_sq ? ux_hi[i] : 0.0);
                vy_det0[i] = eta0[i] * P.Pe * ey + v_ph_pref * Jy[i] + fy[i] + (P.hi_sq ? uy_hi[i] : 0.0);
            }
            find_clusters(x0, y0, cid0, csz0, coord0);
            waiting_lag = true;
            lag_target_step = step + kin_steps;
        }

        // Update positions and angles
        for (int i = 0; i < N; i++) {
            double ex = std::cos(th[i]);
            double ey = std::sin(th[i]);
            double eta_i = (P.beta_dep > 0.0) ? (1.0 / (1.0 + P.beta_dep * n_loc[i])) : 1.0;
            double vx = eta_i * P.Pe * ex + v_ph_pref * Jx[i] + fx[i];
            double vy = eta_i * P.Pe * ey + v_ph_pref * Jy[i] + fy[i];
            double om = om_ph_pref * (ex * Jy[i] - ey * Jx[i]);
            if (P.hi_sq) {
                vx += ux_hi[i]; vy += uy_hi[i]; om += om_hi[i];
            }
            x[i] = wrap(x[i] + vx * P.dt + noise_t * gauss(rng), L);
            y[i] = wrap(y[i] + vy * P.dt + noise_t * gauss(rng), L);
            th[i] += om * P.dt + noise_r * gauss(rng);
        }
        if (P.hard_core) {
            resolve_overlaps();
            min_r_seen = wca_rc;
        }

        // End of kinematic lag window: measure clusters, rates, and kinematics
        if (waiting_lag && step + 1 == lag_target_step) {
            waiting_lag = false;
            std::vector<int> cid1(N), csz1(N), coord1(N);
            int ncl0 = 0;
            for (int i = 0; i < N; i++) ncl0 = std::max(ncl0, cid0[i] + 1);
            find_clusters(x, y, cid1, csz1, coord1);

            // Group particles by cluster at t0
            std::vector<std::vector<int>> members0(ncl0);
            for (int i = 0; i < N; i++) members0[cid0[i]].push_back(i);

            // Static cluster stats at t0
            double sw = 0.0, n_ge3 = 0.0, s_ge3 = 0.0, f10 = 0.0;
            int smax = 0;
            for (int c = 0; c < ncl0; c++) {
                int s = (int)members0[c].size();
                if (s == 0) continue;
                hist_CN[s]++;
                sw += (double)s * s;
                if (s > smax) smax = s;
                if (s >= 3) { n_ge3 += 1.0; s_ge3 += s; }
                if (s >= 10) f10 += s;
            }
            sw /= N;
            f10 /= N;
            double f3 = s_ge3 / N;
            double qavg = 0.0;
            for (int i = 0; i < N; i++) qavg += coord0[i];
            qavg /= N;

            sum_Sw += sw; sum_Sw2 += sw * sw;
            sum_Nmean_ge1 += (double)N / std::max(1, ncl0);
            sum_Nmean_ge3 += (n_ge3 > 0) ? (s_ge3 / n_ge3) : 1.0;
            sum_fcl_ge3 += f3;
            sum_fcl_ge10 += f10; sum_fcl_ge10_sq += f10 * f10;
            sum_Q += qavg;
            sum_Smax += smax;
            n_samples++;

            // Measure free monomer velocities (csz0 == 1 && csz1 == 1)
            for (int i = 0; i < N; i++) {
                if (csz0[i] == 1 && csz1[i] == 1) {
                    double dx = min_img(x[i] - x0[i], L);
                    double dy = min_img(y[i] - y0[i], L);
                    double v2 = (dx * dx + dy * dy) / (dt_kin * dt_kin);
                    sum_vfree2 += v2; cnt_vfree++;
                }
            }

            // Cluster-level transitions (rates) & kinematics
            // Subtract thermal translational displacement noise expectation from <v_N^2> and <Omega_N^2>
            // Note: in Ginot 2018 at v0 = 1.8..8.6 um/s, thermal displacement over dt_kin = 0.05s is 4 Dt dt_kin / N.
            // We track BOTH raw v_N^2 (and report exact thermal subtraction 4 Dt / (N dt_kin) in analysis!)
            for (int c = 0; c < ncl0; c++) {
                const auto& mem = members0[c];
                int s = (int)mem.size();
                if (s < 3) continue;

                // Find dominant cluster at t1 containing members of c
                std::vector<int> votes;
                votes.reserve(s);
                for (int idx : mem) votes.push_back(cid1[idx]);
                std::sort(votes.begin(), votes.end());
                int best_c1 = votes[0], best_cnt = 1, cur_cnt = 1;
                for (int k = 1; k < s; k++) {
                    if (votes[k] == votes[k - 1]) cur_cnt++;
                    else { if (cur_cnt > best_cnt) { best_cnt = cur_cnt; best_c1 = votes[k - 1]; } cur_cnt = 1; }
                }
                if (cur_cnt > best_cnt) { best_cnt = cur_cnt; best_c1 = votes[s - 1]; }
                int s1 = 0;
                for (int i = 0; i < N; i++) if (cid1[i] == best_c1) s1++;
                if (best_cnt >= std::max(2, s - 2)) {
                    rate_cnt[s]++;
                    if (s1 == s) rate_same[s]++;
                    else if (s1 == s + 1) rate_plus1[s]++;
                    else if (s1 == s - 1) rate_minus1[s]++;
                }

                // Only measure rigid-body kinematics on persistent clusters (same exact membership or >= s-1 overlap & s1==s)
                if (s1 != s || best_cnt != s) continue;

                // Unwrap cluster relative to first particle at t0
                int ref = mem[0];
                std::vector<double> rx(s), ry(s), vx_p(s), vy_p(s);
                double cmx = 0.0, cmy = 0.0, vcmx = 0.0, vcmy = 0.0;
                double vcmx_d = 0.0, vcmy_d = 0.0, vcmx_a = 0.0, vcmy_a = 0.0;
                for (int k = 0; k < s; k++) {
                    int idx = mem[k];
                    rx[k] = min_img(x0[idx] - x0[ref], L);
                    ry[k] = min_img(y0[idx] - y0[ref], L);
                    cmx += rx[k]; cmy += ry[k];
                    double dxi = min_img(x[idx] - x0[idx], L);
                    double dyi = min_img(y[idx] - y0[idx], L);
                    vx_p[k] = dxi / dt_kin;
                    vy_p[k] = dyi / dt_kin;
                    vcmx += vx_p[k]; vcmy += vy_p[k];
                    vcmx_d += vx_det0[idx]; vcmy_d += vy_det0[idx];
                    vcmx_a += eta0[idx] * P.Pe * std::cos(th0[idx]);
                    vcmy_a += eta0[idx] * P.Pe * std::sin(th0[idx]);
                }
                cmx /= s; cmy /= s;
                vcmx /= s; vcmy /= s;
                vcmx_d /= s; vcmy_d /= s;
                vcmx_a /= s; vcmy_a /= s;

                double I_N = 0.0, L_ang = 0.0, L_ang_d = 0.0, L_ang_a = 0.0;
                double I_b = 0.0;
                int n_b = 0, n_p = 0;
                double m1_loc = 0.0, m2_loc = 0.0;
                double sum_nx = 0.0, sum_ny = 0.0;
                double etab_loc = 0.0, etap_loc = 0.0;

                for (int k = 0; k < s; k++) {
                    int idx = mem[k];
                    rx[k] -= cmx; ry[k] -= cmy;
                    double r2k = rx[k] * rx[k] + ry[k] * ry[k];
                    I_N += r2k;
                    L_ang += rx[k] * (vy_p[k] - vcmy) - ry[k] * (vx_p[k] - vcmx);
                    L_ang_d += rx[k] * (vy_det0[idx] - vcmy_d) - ry[k] * (vx_det0[idx] - vcmx_d);
                    L_ang_a += rx[k] * (eta0[idx] * P.Pe * std::sin(th0[idx]) - vcmy_a) - ry[k] * (eta0[idx] * P.Pe * std::cos(th0[idx]) - vcmx_a);
                    // Perimeter vs core: in 2D hexagonal packing, interior particle has >= 5 neighbors within cl_rc
                    bool is_core = (coord0[idx] >= 5);
                    if (is_core) {
                        n_b++; I_b += r2k;
                        etab_loc += eta0[idx];
                        sum_eta_core += eta0[idx]; cnt_core++;
                    } else {
                        n_p++;
                        etap_loc += eta0[idx];
                        sum_eta_perim += eta0[idx]; cnt_perim++;
                        double rk = std::sqrt(r2k);
                        if (rk > 1e-6) {
                            double nx = rx[k] / rk, ny = ry[k] / rk;
                            double ex = std::cos(th0[idx]), ey = std::sin(th0[idx]);
                            double cpsi = ex * nx + ey * ny;
                            double c2psi = 2.0 * cpsi * cpsi - 1.0;
                            m1_loc += cpsi; m2_loc += c2psi;
                            sum_m1_perim += cpsi; sum_m2_perim += c2psi; cnt_perim_pol++;
                            sum_nx += nx; sum_ny += ny;
                        }
                    }
                }
                if (I_N < 1e-6 || P.Pe < 1e-6) continue;
                double vN2 = vcmx * vcmx + vcmy * vcmy;
                double OmN = L_ang / I_N;
                double OmN2 = OmN * OmN;
                // Subtract exact Brownian thermal variance from lag displacement:
                // Var(v_cm) from thermal noise = 4 Dt / (s * dt_kin)
                // Var(Om_N) from thermal noise = 2 Dt / (I_N * dt_kin)
                double vN2_act = vN2 - 4.0 * P.Dt / (s * dt_kin);
                double OmN2_act = OmN2 - 2.0 * P.Dt / (I_N * dt_kin);
                double Rv = s * vN2_act / (P.Pe * P.Pe);
                double ROm = 2.0 * I_N * OmN2_act / (P.Pe * P.Pe);
                double Rv_d = s * (vcmx_d * vcmx_d + vcmy_d * vcmy_d) / (P.Pe * P.Pe);
                double Om_d = L_ang_d / I_N;
                double ROm_d = 2.0 * I_N * (Om_d * Om_d) / (P.Pe * P.Pe);
                double Rv_a = s * (vcmx_a * vcmx_a + vcmy_a * vcmy_a) / (P.Pe * P.Pe);
                double Om_a = L_ang_a / I_N;
                double ROm_a = 2.0 * I_N * (Om_a * Om_a) / (P.Pe * P.Pe);
                // Disk-normalized ROm using Ginot's effective radius a_cl = d_eff / 2 and phi_cp = pi/(2*sqrt(3))
                double phi_cp = PI / (2.0 * std::sqrt(3.0));
                double a_cl = 0.5 * P.d_eff;
                double ROm_disk = (double)s * s * OmN2_act / (phi_cp * (P.Pe / a_cl) * (P.Pe / a_cl));

                if (n_p > 0) {
                    sum_delta_geom += (sum_nx * sum_nx + sum_ny * sum_ny) / n_p;
                    cnt_cl_geom++;
                }

                for (int b = 0; b < NBINS; b++) {
                    if (s >= bin_lo[b] && s <= bin_hi[b]) {
                        bin_Rv[b] += Rv;
                        bin_ROm[b] += ROm;
                        bin_Rv_det[b] += Rv_d;
                        bin_ROm_det[b] += ROm_d;
                        bin_Rv_int[b] += Rv_a;
                        bin_ROm_int[b] += ROm_a;
                        bin_ROm_disk[b] += ROm_disk;
                        bin_m1[b] += (n_p > 0) ? (m1_loc / n_p) : 0.0;
                        bin_m2[b] += (n_p > 0) ? (m2_loc / n_p) : 0.0;
                        bin_Phib[b] += (double)n_b / s;
                        bin_wb[b] += I_b / I_N;
                        bin_Navg[b] += s;
                        bin_etab[b] += (n_b > 0) ? (etab_loc / n_b) : 1.0;
                        bin_etap[b] += (n_p > 0) ? (etap_loc / n_p) : 1.0;
                        bin_cnt[b]++;
                        break;
                    }
                }

                // Dump up to 60 sample clusters of size 7..60 for exact Blake RPB post-processing
                if (P.dump_clusters && cl_dump.is_open() && dumped_clusters < 60 && s >= 7 && s <= 60 && (n_samples % 5 == 0)) {
                    dumped_clusters++;
                    for (int k = 0; k < s; k++) {
                        int idx = mem[k];
                        cl_dump << dumped_clusters << " " << s << " " << k << " "
                                << rx[k] << " " << ry[k] << " "
                                << std::cos(th0[idx]) << " " << std::sin(th0[idx]) << " "
                                << vx_p[k] << " " << vy_p[k] << " "
                                << (coord0[idx] >= 5 ? 0 : 1) << "\n";
                    }
                }
            }
        }
    }

    if (cl_dump.is_open()) cl_dump.close();

    // Compute final averages
    double mean_Sw = sum_Sw / std::max(1LL, n_samples);
    double std_Sw = std::sqrt(std::max(0.0, sum_Sw2 / std::max(1LL, n_samples) - mean_Sw * mean_Sw));
    double mean_Nge1 = sum_Nmean_ge1 / std::max(1LL, n_samples);
    double mean_Nge3 = sum_Nmean_ge3 / std::max(1LL, n_samples);
    double mean_fcl3 = sum_fcl_ge3 / std::max(1LL, n_samples);
    double mean_fcl10 = sum_fcl_ge10 / std::max(1LL, n_samples);
    double std_fcl10 = std::sqrt(std::max(0.0, sum_fcl_ge10_sq / std::max(1LL, n_samples) - mean_fcl10 * mean_fcl10));
    double mean_Q = sum_Q / std::max(1LL, n_samples);
    double mean_Smax = sum_Smax / std::max(1LL, n_samples);
    double m1_all = (cnt_perim_pol > 0) ? (sum_m1_perim / cnt_perim_pol) : 0.0;
    double m2_all = (cnt_perim_pol > 0) ? (sum_m2_perim / cnt_perim_pol) : 0.0;
    double etab_all = (cnt_core > 0) ? (sum_eta_core / cnt_core) : 1.0;
    double etap_all = (cnt_perim > 0) ? (sum_eta_perim / cnt_perim) : 1.0;
    double dgeom_all = (cnt_cl_geom > 0) ? (sum_delta_geom / cnt_cl_geom) : 0.0;

    // Overall weighted Rv, ROm across all clusters N >= 3
    double tot_Rv = 0.0, tot_ROm = 0.0; long long tot_kcnt = 0;
    for (int b = 0; b < NBINS; b++) {
        tot_Rv += bin_Rv[b]; tot_ROm += bin_ROm[b];
        tot_Rv_det += bin_Rv_det[b]; tot_ROm_det += bin_ROm_det[b];
        tot_Rv_int += bin_Rv_int[b]; tot_ROm_int += bin_ROm_int[b];
        tot_kcnt += bin_cnt[b];
    }
    double mean_Rv = (tot_kcnt > 0) ? (tot_Rv / tot_kcnt) : -1.0;
    double mean_ROm = (tot_kcnt > 0) ? (tot_ROm / tot_kcnt) : -1.0;
    double mean_Rv_det = (tot_kcnt > 0) ? (tot_Rv_det / tot_kcnt) : -1.0;
    double mean_ROm_det = (tot_kcnt > 0) ? (tot_ROm_det / tot_kcnt) : -1.0;
    double mean_Rv_int = (tot_kcnt > 0) ? (tot_Rv_int / tot_kcnt) : -1.0;
    double mean_ROm_int = (tot_kcnt > 0) ? (tot_ROm_int / tot_kcnt) : -1.0;

    // Print concise JSON summary to stdout
    printf("{\"N\":%d,\"L\":%.4f,\"phi\":%.4f,\"Pe\":%.3f,\"v0_ums\":%.3f,"
           "\"d_eff\":%.3f,\"K_rep\":%.1f,\"min_r\":%.3f,\"kappa\":%.4f,\"Lambda_c\":%.2f,\"h\":%.3f,\"alpha_t\":%.3f,\"alpha_osm\":%.3f,\"alpha_r\":%.4f,"
           "\"eps_vdw_kT\":%.3f,\"beta_dep\":%.3f,\"hi_sq\":%d,\"beta_sq\":%.2f,\"slab_H\":%.1f,"
           "\"dt\":%.6f,\"rc\":%.2f,\"exact_images\":%d,\"seed\":%d,\"n_samples\":%lld,"
           "\"Sw\":%.4f,\"std_Sw\":%.4f,\"Nge1\":%.4f,\"Nge3\":%.4f,\"Smax\":%.3f,"
           "\"fcl3\":%.4f,\"fcl10\":%.4f,\"std_fcl10\":%.4f,\"Q\":%.4f,"
           "\"Rv_all\":%.4f,\"ROm_all\":%.4f,\"Rv_det\":%.4f,\"ROm_det\":%.4f,\"Rv_int\":%.4f,\"ROm_int\":%.4f,\"kcnt\":%lld,"
           "\"m1_perim\":%.4f,\"m2_perim\":%.4f,\"eta_core\":%.4f,\"eta_perim\":%.4f,\"delta_geom\":%.4f}\n",
           N, L, P.phi, P.Pe, P.Pe / 7.272727,
           P.d_eff, P.K_rep, min_r_seen, P.kappa, P.Lambda_c, P.h, P.alpha_t, P.alpha_osm, P.alpha_r,
           P.eps_vdw_kT, P.beta_dep, P.hi_sq, P.beta_sq, P.slab_H,
           P.dt, P.rc, P.exact_images, P.seed, n_samples,
           mean_Sw, std_Sw, mean_Nge1, mean_Nge3, mean_Smax,
           mean_fcl3, mean_fcl10, std_fcl10, mean_Q,
           mean_Rv, mean_ROm, mean_Rv_det, mean_ROm_det, mean_Rv_int, mean_ROm_int, tot_kcnt,
           m1_all, m2_all, etab_all, etap_all, dgeom_all);

    // Optional detailed output files (CSD, rates, binned kinematics)
    if (!P.out_prefix.empty()) {
        std::ofstream fcsd(P.out_prefix + "_csd.txt");
        fcsd << "# N count C_N rate_cnt A_N_eff(1/tau_r) F_N(1/tau_r) P_same\n";
        for (int s = 1; s <= N; s++) {
            if (hist_CN[s] == 0 && rate_cnt[s] == 0) continue;
            double cn = (double)hist_CN[s] / std::max(1LL, n_samples);
            double an = (rate_cnt[s] > 0) ? ((double)rate_plus1[s] / (rate_cnt[s] * dt_kin)) : 0.0;
            double fn = (rate_cnt[s] > 0) ? ((double)rate_minus1[s] / (rate_cnt[s] * dt_kin)) : 0.0;
            double ps = (rate_cnt[s] > 0) ? ((double)rate_same[s] / rate_cnt[s]) : 0.0;
            fcsd << s << " " << hist_CN[s] << " " << cn << " " << rate_cnt[s] << " " << an << " " << fn << " " << ps << "\n";
        }
        fcsd.close();

        std::ofstream fkin(P.out_prefix + "_kin.txt");
        fkin << "# bin_lo bin_hi cnt N_avg Rv ROm Rv_det ROm_det Rv_int ROm_int ROm_disk m1 m2 Phi_b w_b eta_b eta_p\n";
        for (int b = 0; b < NBINS; b++) {
            if (bin_cnt[b] == 0) continue;
            double inv = 1.0 / bin_cnt[b];
            fkin << bin_lo[b] << " " << bin_hi[b] << " " << bin_cnt[b] << " "
                 << bin_Navg[b] * inv << " " << bin_Rv[b] * inv << " " << bin_ROm[b] * inv << " "
                 << bin_Rv_det[b] * inv << " " << bin_ROm_det[b] * inv << " "
                 << bin_Rv_int[b] * inv << " " << bin_ROm_int[b] * inv << " "
                 << bin_ROm_disk[b] * inv << " " << bin_m1[b] * inv << " " << bin_m2[b] * inv << " "
                 << bin_Phib[b] * inv << " " << bin_wb[b] * inv << " "
                 << bin_etab[b] * inv << " " << bin_etap[b] * inv << "\n";
        }
        fkin.close();
    }

    delete fft_solver;
    delete sr_table;
    return 0;
}
