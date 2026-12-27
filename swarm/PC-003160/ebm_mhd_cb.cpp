// 3D Compressible Expanding-Box MHD (EBM-MHD) Pseudo-Spectral Solver
// + Local-Mean-Field Directional-Stability Conditioning (Wang+16 / OM20 test),
//   Separate Inward/Outward Critical-Balance Distributions P(chi+), P(chi-),
//   and 3-Way Mode Decomposition (Alfvénic vs Compressible/Nonpropagating vs Quasi-Parallel).
//
// Exact comoving EBM-MHD equations (x = radial, y', z' = expanding transverse; a(t) = 1 + a_dot*t):
//   rho_t = a^2 * rho,   p_t = a^(2*gamma) * p,   B_t = (a^2 Bx, a By, a Bz),   u_t = (ux, uy/a, uz/a)
//   d_t rho_t = -div'(rho_t * u_t)
//   d_t B_t   = curl'(u_t x B_t)                             [exact div'(B_t) = 0]
//   d_t u     = -(u_t . grad') u - (a^2/rho_t) grad_phys(p + B^2/2)
//               + (1/rho_t) (B_t . grad') B - (a_dot/a)(0, uy, uz)
//   d_t p_t   = -(u_t . grad') p_t - gamma * p_t * div'(u_t)
//
// Compile:
//   g++ -O3 -fopenmp -std=c++17 submission/PC-003160/ebm_mhd_cb.cpp -Wl,--no-as-needed \
//       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
//       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o .tmp/PC-003160/ebm_mhd_cb

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <omp.h>

extern "C" {
typedef double fftw_complex[2];
typedef struct fftw_plan_s* fftw_plan;
int fftw_init_threads(void);
void fftw_plan_with_nthreads(int nthreads);
void fftw_cleanup_threads(void);
void* fftw_malloc(size_t n);
void fftw_free(void* p);
fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double* in, fftw_complex* out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex* in, double* out, unsigned flags);
void fftw_execute_dft_r2c(const fftw_plan p, double* in, fftw_complex* out);
void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex* in, double* out);
void fftw_destroy_plan(fftw_plan p);
}
static const unsigned FFTW_MEASURE_FLAG = 0U;
static const unsigned FFTW_ESTIMATE_FLAG = (1U << 6);

constexpr double PI = 3.14159265358979323846;

struct Params {
    int N = 64;
    double Lx = 2.0 * PI, Ly = 2.0 * PI, Lz = 2.0 * PI;
    double gamma_ad = 5.0 / 3.0;
    double beta0 = 0.5;
    double a_dot = 0.1;
    double a_end = 4.0;
    double t_end = 10.0;
    double dt_fac = 1.0;
    double cfl = 0.30;
    double dt_max = 0.15;

    std::string mode = "run";        // "validate" or "run"
    std::string ic = "cmhd_imb";     // "cmhd_imb", "cmhd_bal", "cmhd_mix"
    double dB_amp = 0.35;            // initial rms |dB|/B0
    double sigma_c0 = 0.85;          // initial cross helicity
    double qpar_amp = 0.0;           // injected quasi-parallel wave rms amplitude (for cmhd_mix)
    double pbs_amp = 0.0;            // injected nonpropagating pressure-balanced structure rms (for cmhd_mix)
    double nu4 = 8.0;                // 4th-order grid-normalized hyperdiffusivity rate at k_cut
    int seed = 3160;
    int nthreads = 3;
    int diag_every = 20;
    std::string out_prefix = ".tmp/PC-003160/cmhd";
    std::string snap_a_list = "1.5,2.5,4.0";
};

struct Grid3D {
    int Nx, Ny, Nz, Nzc;
    size_t Ntot, Nspec;
    double Lx, Ly, Lz;
    std::vector<double> kx, ky, kz;
    std::vector<uint8_t> dealias;
    std::vector<double> damp_k;
    fftw_plan plan_r2c = nullptr, plan_c2r = nullptr;

    void init(const Params& P) {
        Nx = Ny = Nz = P.N; Nzc = Nz / 2 + 1;
        Lx = P.Lx; Ly = P.Ly; Lz = P.Lz;
        Ntot = (size_t)Nx * Ny * Nz;
        Nspec = (size_t)Nx * Ny * Nzc;
        kx.resize(Nx); ky.resize(Ny); kz.resize(Nzc);
        for (int i = 0; i < Nx; ++i) kx[i] = 2.0 * PI * ((i <= Nx/2) ? i : (i - Nx)) / Lx;
        for (int j = 0; j < Ny; ++j) ky[j] = 2.0 * PI * ((j <= Ny/2) ? j : (j - Ny)) / Ly;
        for (int k = 0; k < Nzc; ++k) kz[k] = 2.0 * PI * k / Lz;

        int kcut = P.N / 3;
        dealias.assign(Nspec, 1);
        damp_k.assign(Nspec, 0.0);
        for (int i = 0; i < Nx; ++i) {
            int mx = (i <= Nx/2) ? i : (i - Nx);
            for (int j = 0; j < Ny; ++j) {
                int my = (j <= Ny/2) ? j : (j - Ny);
                for (int k = 0; k < Nzc; ++k) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (std::abs(mx) > kcut || std::abs(my) > kcut || k > kcut) dealias[idx] = 0;
                    double q2 = ((double)(mx*mx + my*my + k*k)) / std::max(1.0, (double)(kcut * kcut));
                    damp_k[idx] = P.nu4 * q2 * q2;
                }
            }
        }
        double* tr = (double*)fftw_malloc(sizeof(double) * Ntot);
        fftw_complex* tc = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
        plan_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, tr, tc, FFTW_ESTIMATE_FLAG);
        plan_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, tc, tr, FFTW_ESTIMATE_FLAG);
        fftw_free(tr); fftw_free(tc);
    }
    ~Grid3D() {
        if (plan_r2c) fftw_destroy_plan(plan_r2c);
        if (plan_c2r) fftw_destroy_plan(plan_c2r);
    }
    void r2c(double* r, fftw_complex* c) const {
        fftw_execute_dft_r2c(plan_r2c, r, c);
        double invN = 1.0 / (double)Ntot;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nspec; ++i) { c[i][0] *= invN; c[i][1] *= invN; }
    }
    void c2r(const fftw_complex* c, double* r, fftw_complex* work) const {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nspec; ++i) { work[i][0] = c[i][0]; work[i][1] = c[i][1]; }
        fftw_execute_dft_c2r(plan_c2r, work, r);
    }
};

// 8 spectral variables: 0=rho_t, 1=ux, 2=uy, 3=uz, 4=Btx, 5=Bty, 6=Btz, 7=p_t
struct MState {
    fftw_complex* f[8];
    size_t Nspec;
    MState(size_t n) : Nspec(n) {
        for (int c = 0; c < 8; ++c) {
            f[c] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * n);
            std::memset(f[c], 0, sizeof(fftw_complex) * n);
        }
    }
    ~MState() { for (int c = 0; c < 8; ++c) fftw_free(f[c]); }
};

struct MWork {
    // Reusable real & complex buffers
    double *rho_t, *ux, *uy, *uz, *Btx, *Bty, *Btz, *p_t;
    double *r1, *r2, *r3, *divu;
    fftw_complex *c1, *c2, *c3, *work;
    MWork(size_t nt, size_t ns) {
        auto ar = [&]() { return (double*)fftw_malloc(sizeof(double) * nt); };
        auto ac = [&]() { return (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * ns); };
        rho_t = ar(); ux = ar(); uy = ar(); uz = ar();
        Btx = ar(); Bty = ar(); Btz = ar(); p_t = ar();
        r1 = ar(); r2 = ar(); r3 = ar(); divu = ar();
        c1 = ac(); c2 = ac(); c3 = ac(); work = ac();
    }
    ~MWork() {
        for (double* p : {rho_t, ux, uy, uz, Btx, Bty, Btz, p_t, r1, r2, r3, divu}) fftw_free(p);
        for (fftw_complex* p : {c1, c2, c3, work}) fftw_free(p);
    }
};

void clean_divB(const Grid3D& G, MState& S) {
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) {
                    for (int c = 0; c < 8; ++c) { S.f[c][idx][0] = 0.0; S.f[c][idx][1] = 0.0; }
                    continue;
                }
                double k2 = G.kx[i]*G.kx[i] + G.ky[j]*G.ky[j] + G.kz[k]*G.kz[k];
                if (k2 > 1e-24) {
                    double dr = (G.kx[i]*S.f[4][idx][0] + G.ky[j]*S.f[5][idx][0] + G.kz[k]*S.f[6][idx][0]) / k2;
                    double di = (G.kx[i]*S.f[4][idx][1] + G.ky[j]*S.f[5][idx][1] + G.kz[k]*S.f[6][idx][1]) / k2;
                    S.f[4][idx][0] -= G.kx[i]*dr; S.f[4][idx][1] -= G.kx[i]*di;
                    S.f[5][idx][0] -= G.ky[j]*dr; S.f[5][idx][1] -= G.ky[j]*di;
                    S.f[6][idx][0] -= G.kz[k]*dr; S.f[6][idx][1] -= G.kz[k]*di;
                }
            }
        }
    }
}

void compute_mhd_rhs(const Grid3D& G, const Params& P, const MState& S, double a,
                     MState& rhs, MWork& W, double& vmax_out) {
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    size_t Ntot = G.Ntot, Nspec = G.Nspec;
    double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a;
    double inv_a2g = std::pow(a, -2.0 * P.gamma_ad);

    // 1. Inverse FFT of all 8 fields
    G.c2r(S.f[0], W.rho_t, W.work);
    G.c2r(S.f[1], W.ux, W.work);
    G.c2r(S.f[2], W.uy, W.work);
    G.c2r(S.f[3], W.uz, W.work);
    G.c2r(S.f[4], W.Btx, W.work);
    G.c2r(S.f[5], W.Bty, W.work);
    G.c2r(S.f[6], W.Btz, W.work);
    G.c2r(S.f[7], W.p_t, W.work);

    // Floor rho_t & p_t mildly for robustness + compute max fast-magnetosonic signal speed
    double vmax = 0.0;
    #pragma omp parallel for reduction(max:vmax) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        if (W.rho_t[i] < 0.05) W.rho_t[i] = 0.05;
        if (W.p_t[i] < 1e-4) W.p_t[i] = 1e-4;
        double rho = W.rho_t[i] * inv_a2;
        double p = W.p_t[i] * inv_a2g;
        double Bx = W.Btx[i] * inv_a2, By = W.Bty[i] * inv_a, Bz = W.Btz[i] * inv_a;
        double vA2 = (Bx*Bx + By*By + Bz*Bz) / rho;
        double cs2 = P.gamma_ad * p / rho;
        double cf = std::sqrt(vA2 + cs2);
        double vx = std::abs(W.ux[i]) + cf;
        double vy = (std::abs(W.uy[i]) + cf) * inv_a;
        double vz = (std::abs(W.uz[i]) + cf) * inv_a;
        double vm = std::max({vx, vy, vz});
        if (vm > vmax) vmax = vm;
    }
    vmax_out = vmax;

    // 2. Continuity: d_t rho_t = -div'(rho_t * u_t)
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        W.r1[i] = W.rho_t[i] * W.ux[i];
        W.r2[i] = W.rho_t[i] * W.uy[i] * inv_a;
        W.r3[i] = W.rho_t[i] * W.uz[i] * inv_a;
    }
    G.r2c(W.r1, W.c1); G.r2c(W.r2, W.c2); G.r2c(W.r3, W.c3);
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) { rhs.f[0][idx][0] = rhs.f[0][idx][1] = 0.0; continue; }
                // -i*(kx*c1 + ky*c2 + kz*c3) = (Im, -Re)
                double sr = G.kx[i]*W.c1[idx][0] + G.ky[j]*W.c2[idx][0] + G.kz[k]*W.c3[idx][0];
                double si = G.kx[i]*W.c1[idx][1] + G.ky[j]*W.c2[idx][1] + G.kz[k]*W.c3[idx][1];
                rhs.f[0][idx][0] =  si;
                rhs.f[0][idx][1] = -sr;
            }
        }
    }

    // 3. Induction: d_t B_t = curl'(u_t x B_t)
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double utx = W.ux[i], uty = W.uy[i] * inv_a, utz = W.uz[i] * inv_a;
        W.r1[i] = uty * W.Btz[i] - utz * W.Bty[i];
        W.r2[i] = utz * W.Btx[i] - utx * W.Btz[i];
        W.r3[i] = utx * W.Bty[i] - uty * W.Btx[i];
    }
    G.r2c(W.r1, W.c1); G.r2c(W.r2, W.c2); G.r2c(W.r3, W.c3);
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) {
                    rhs.f[4][idx][0] = rhs.f[4][idx][1] = 0.0;
                    rhs.f[5][idx][0] = rhs.f[5][idx][1] = 0.0;
                    rhs.f[6][idx][0] = rhs.f[6][idx][1] = 0.0;
                    continue;
                }
                // curl' E = i * (k x E): i*(a + i*b) = (-b, a)
                double cx_r = G.ky[j]*W.c3[idx][0] - G.kz[k]*W.c2[idx][0];
                double cx_i = G.ky[j]*W.c3[idx][1] - G.kz[k]*W.c2[idx][1];
                double cy_r = G.kz[k]*W.c1[idx][0] - G.kx[i]*W.c3[idx][0];
                double cy_i = G.kz[k]*W.c1[idx][1] - G.kx[i]*W.c3[idx][1];
                double cz_r = G.kx[i]*W.c2[idx][0] - G.ky[j]*W.c1[idx][0];
                double cz_i = G.kx[i]*W.c2[idx][1] - G.ky[j]*W.c1[idx][1];
                rhs.f[4][idx][0] = -cx_i; rhs.f[4][idx][1] = cx_r;
                rhs.f[5][idx][0] = -cy_i; rhs.f[5][idx][1] = cy_r;
                rhs.f[6][idx][0] = -cz_i; rhs.f[6][idx][1] = cz_r;
            }
        }
    }

    // 4. div'(u_t) in real space (needed for pressure equation)
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) { W.c1[idx][0] = W.c1[idx][1] = 0.0; continue; }
                double dr = G.kx[i]*S.f[1][idx][0] + inv_a*G.ky[j]*S.f[2][idx][0] + inv_a*G.kz[k]*S.f[3][idx][0];
                double di = G.kx[i]*S.f[1][idx][1] + inv_a*G.ky[j]*S.f[2][idx][1] + inv_a*G.kz[k]*S.f[3][idx][1];
                W.c1[idx][0] = -di; W.c1[idx][1] = dr;
            }
        }
    }
    G.c2r(W.c1, W.divu, W.work);

    // 5. Pressure: d_t p_t = -(u_t . grad') p_t - gamma * p_t * div'(u_t)
    // Compute grad' p_t in real space
    auto grad_spec_to_real = [&](const fftw_complex* src, double* gx, double* gy, double* gz) {
        for (int dir = 0; dir < 3; ++dir) {
            #pragma omp parallel for collapse(2) schedule(static)
            for (int i = 0; i < Nx; ++i) {
                for (int j = 0; j < Ny; ++j) {
                    for (int k = 0; k < Nzc; ++k) {
                        size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                        if (!G.dealias[idx]) { W.c1[idx][0] = W.c1[idx][1] = 0.0; continue; }
                        double kv = (dir == 0) ? G.kx[i] : ((dir == 1) ? G.ky[j] : G.kz[k]);
                        W.c1[idx][0] = -kv * src[idx][1];
                        W.c1[idx][1] =  kv * src[idx][0];
                    }
                }
            }
            G.c2r(W.c1, (dir == 0 ? gx : (dir == 1 ? gy : gz)), W.work);
        }
    };

    grad_spec_to_real(S.f[7], W.r1, W.r2, W.r3);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double adv = W.ux[i] * W.r1[i] + (W.uy[i] * inv_a) * W.r2[i] + (W.uz[i] * inv_a) * W.r3[i];
        W.r1[i] = -adv - P.gamma_ad * W.p_t[i] * W.divu[i];
    }
    G.r2c(W.r1, rhs.f[7]);

    // 6. Total pressure P_tot = p + B^2 / 2 -> compute grad_phys(P_tot)
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double Bx = W.Btx[i] * inv_a2, By = W.Bty[i] * inv_a, Bz = W.Btz[i] * inv_a;
        W.r1[i] = W.p_t[i] * inv_a2g + 0.5 * (Bx*Bx + By*By + Bz*Bz);
    }
    G.r2c(W.r1, W.c2); // W.c2 = P_tot_hat

    // Accumulate momentum RHS in real space (component by component to save memory!)
    double g_exp = P.a_dot / a;
    for (int comp = 0; comp < 3; ++comp) {
        // grad' u_comp
        grad_spec_to_real(S.f[1 + comp], W.r1, W.r2, W.r3);
        // Store -(u_t . grad') u_comp - g_exp*u_comp(y,z) in divu buffer temporarily? No, use extra small loop:
        // Wait: we still need grad' B_comp and grad_phys_comp P_tot! Let's compute grad_phys_comp(P_tot) via c1 -> r_ptot
        // Let's allocate 1 temporary array? Even easier: reuse W.divu (we already finished pressure!) for accum!
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) {
            double adv = W.ux[i] * W.r1[i] + (W.uy[i] * inv_a) * W.r2[i] + (W.uz[i] * inv_a) * W.r3[i];
            double damp = (comp == 0) ? 0.0 : (g_exp * (comp == 1 ? W.uy[i] : W.uz[i]));
            W.divu[i] = -adv - damp;
        }
        // grad' B_comp_phys: B_x = inv_a2 * Btx, B_y = inv_a * Bty, B_z = inv_a * Btz
        double bscale = (comp == 0) ? inv_a2 : inv_a;
        grad_spec_to_real(S.f[4 + comp], W.r1, W.r2, W.r3);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) {
            double tens = (W.Btx[i] * W.r1[i] + W.Bty[i] * W.r2[i] + W.Btz[i] * W.r3[i]) * bscale / W.rho_t[i];
            W.divu[i] += tens;
        }
        // - (a^2 / rho_t) * d_phys_comp (P_tot)
        double gscale = (comp == 0) ? 1.0 : inv_a;
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) {
                for (int k = 0; k < Nzc; ++k) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!G.dealias[idx]) { W.c1[idx][0] = W.c1[idx][1] = 0.0; continue; }
                    double kv = gscale * ((comp == 0) ? G.kx[i] : ((comp == 1) ? G.ky[j] : G.kz[k]));
                    W.c1[idx][0] = -kv * W.c2[idx][1];
                    W.c1[idx][1] =  kv * W.c2[idx][0];
                }
            }
        }
        G.c2r(W.c1, W.r1, W.work);
        double a2 = a * a;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) {
            W.divu[i] -= (a2 / W.rho_t[i]) * W.r1[i];
        }
        G.r2c(W.divu, rhs.f[1 + comp]);
    }

    // Dealias all RHS arrays
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        if (!G.dealias[i]) {
            for (int c = 0; c < 8; ++c) rhs.f[c][i][0] = rhs.f[c][i][1] = 0.0;
        }
    }
}

// SSPRK3 with exact integrating factor hyperdiffusion on k > 0
void step_ssprk3(const Grid3D& G, const Params& P, MState& S, double a, double dt,
                 MState& S1, MState& S2, MState& rhs, MWork& W, double& vmax_out) {
    size_t Nspec = G.Nspec;
    double vm = 0.0;
    // Standard SSPRK3 + exact end-of-step exponential hyperdiffusion
    compute_mhd_rhs(G, P, S, a, rhs, W, vm);
    vmax_out = vm;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        for (int c = 0; c < 8; ++c) {
            S1.f[c][i][0] = S.f[c][i][0] + dt * rhs.f[c][i][0];
            S1.f[c][i][1] = S.f[c][i][1] + dt * rhs.f[c][i][1];
        }
    }
    double vm2 = 0.0;
    compute_mhd_rhs(G, P, S1, a + P.a_dot * dt, rhs, W, vm2);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        for (int c = 0; c < 8; ++c) {
            S2.f[c][i][0] = 0.75 * S.f[c][i][0] + 0.25 * (S1.f[c][i][0] + dt * rhs.f[c][i][0]);
            S2.f[c][i][1] = 0.75 * S.f[c][i][1] + 0.25 * (S1.f[c][i][1] + dt * rhs.f[c][i][1]);
        }
    }
    double vm3 = 0.0;
    compute_mhd_rhs(G, P, S2, a + 0.5 * P.a_dot * dt, rhs, W, vm3);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        double ef = std::exp(-dt * G.damp_k[i]);
        for (int c = 0; c < 8; ++c) {
            S.f[c][i][0] = ef * ((1.0 / 3.0) * S.f[c][i][0] + (2.0 / 3.0) * (S2.f[c][i][0] + dt * rhs.f[c][i][0]));
            S.f[c][i][1] = ef * ((1.0 / 3.0) * S.f[c][i][1] + (2.0 / 3.0) * (S2.f[c][i][1] + dt * rhs.f[c][i][1]));
        }
    }
    clean_divB(G, S);
}

// ============================================================================
// COMPRESSIBLE LOCAL-FIELD CRITICAL-BALANCE, DIRECTIONAL-STABILITY (WANG+16),
// AND 3-WAY MODE-DECOMPOSITION DIAGNOSTIC ENGINE
// ============================================================================
void run_cmhd_diagnostics(const Grid3D& G, const Params& P, const MState& S, double a,
                          MWork& W, const std::string& prefix, const std::string& tag) {
    int N = G.Nx;
    size_t Ntot = G.Ntot;
    double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a;
    double inv_a2g = std::pow(a, -2.0 * P.gamma_ad);

    // Get physical fields rho, u, B, p in real space
    G.c2r(S.f[0], W.rho_t, W.work);
    G.c2r(S.f[1], W.ux, W.work);
    G.c2r(S.f[2], W.uy, W.work);
    G.c2r(S.f[3], W.uz, W.work);
    G.c2r(S.f[4], W.Btx, W.work);
    G.c2r(S.f[5], W.Bty, W.work);
    G.c2r(S.f[6], W.Btz, W.work);
    G.c2r(S.f[7], W.p_t, W.work);

    std::vector<double> Bx(Ntot), By(Ntot), Bz(Ntot), bmag(Ntot), rho(Ntot);
    std::vector<double> zpx(Ntot), zpy(Ntot), zpz(Ntot), zmx(Ntot), zmy(Ntot), zmz(Ntot);
    double rho_bar = 0, b0x = 0, b0y = 0, b0z = 0;
    for (size_t i = 0; i < Ntot; ++i) {
        rho[i] = W.rho_t[i] * inv_a2;
        Bx[i] = W.Btx[i] * inv_a2; By[i] = W.Bty[i] * inv_a; Bz[i] = W.Btz[i] * inv_a;
        bmag[i] = std::sqrt(Bx[i]*Bx[i] + By[i]*By[i] + Bz[i]*Bz[i]);
        rho_bar += rho[i]; b0x += Bx[i]; b0y += By[i]; b0z += Bz[i];
    }
    rho_bar /= Ntot; b0x /= Ntot; b0y /= Ntot; b0z /= Ntot;
    double inv_sr = 1.0 / std::sqrt(rho_bar);
    double B0_mag = std::sqrt(b0x*b0x + b0y*b0y + b0z*b0z);
    double vA_mean = B0_mag * inv_sr;

    // Outward-rectified Elsasser: since B0 = +B0 x_hat, outward waves have du = -dB/sqrt(rho) => z^+ = u - dB/sqrt(rho), z^- = u + dB/sqrt(rho)!
    double Ep = 0, Em = 0, Eu = 0, Eb = 0, drho2 = 0, dBmag2 = 0, bmag_bar = 0;
    for (size_t i = 0; i < Ntot; ++i) bmag_bar += bmag[i];
    bmag_bar /= Ntot;
    for (size_t i = 0; i < Ntot; ++i) {
        double dbx = (Bx[i] - b0x) * inv_sr, dby = (By[i] - b0y) * inv_sr, dbz = (Bz[i] - b0z) * inv_sr;
        // Outward z^+ = u - db, Inward z^- = u + db (for B0x > 0)
        zpx[i] = W.ux[i] - dbx; zpy[i] = W.uy[i] - dby; zpz[i] = W.uz[i] - dbz;
        zmx[i] = W.ux[i] + dbx; zmy[i] = W.uy[i] + dby; zmz[i] = W.uz[i] + dbz;
        Ep += 0.25 * (zpx[i]*zpx[i] + zpy[i]*zpy[i] + zpz[i]*zpz[i]);
        Em += 0.25 * (zmx[i]*zmx[i] + zmy[i]*zmy[i] + zmz[i]*zmz[i]);
        Eu += 0.5 * (W.ux[i]*W.ux[i] + W.uy[i]*W.uy[i] + W.uz[i]*W.uz[i]);
        Eb += 0.5 * (dbx*dbx + dby*dby + dbz*dbz);
        double dr = (rho[i] - rho_bar) / rho_bar;
        double dm = (bmag[i] - bmag_bar) / std::max(bmag_bar, 1e-30);
        drho2 += dr * dr; dBmag2 += dm * dm;
    }
    Ep /= Ntot; Em /= Ntot; Eu /= Ntot; Eb /= Ntot; drho2 /= Ntot; dBmag2 /= Ntot;

    // 1. Spectral 3-way energy decomposition: compressive (k.u != 0), quasi-2D (kx=0), quasi-parallel (|kx| > k_perp_phys)
    double E_comp = 0, E_sol = 0, E_2d = 0, E_qpar = 0, E_tot_u = 0;
    for (int i = 0; i < G.Nx; ++i) {
        for (int j = 0; j < G.Ny; ++j) {
            for (int k = 0; k < G.Nzc; ++k) {
                size_t idx = ((size_t)i * G.Ny + j) * G.Nzc + k;
                if (!G.dealias[idx]) continue;
                double w = (k == 0 || (G.Nz % 2 == 0 && k == G.Nzc - 1)) ? 1.0 : 2.0;
                double kpx = G.kx[i], kpy = G.ky[j] * inv_a, kpz = G.kz[k] * inv_a;
                double k2 = kpx*kpx + kpy*kpy + kpz*kpz;
                if (k2 < 1e-24) continue;
                double uxr = S.f[1][idx][0], uxi = S.f[1][idx][1];
                double uyr = S.f[2][idx][0], uyi = S.f[2][idx][1];
                double uzr = S.f[3][idx][0], uzi = S.f[3][idx][1];
                double u2 = 0.5 * w * (uxr*uxr + uxi*uxi + uyr*uyr + uyi*uyi + uzr*uzr + uzi*uzi);
                double ku_r = kpx*uxr + kpy*uyr + kpz*uzr;
                double ku_i = kpx*uxi + kpy*uyi + kpz*uzi;
                double uc2 = 0.5 * w * (ku_r*ku_r + ku_i*ku_i) / k2;
                E_comp += uc2; E_sol += (u2 - uc2); E_tot_u += u2;
                double bxr = S.f[4][idx][0]*inv_a2*inv_sr, bxi = S.f[4][idx][1]*inv_a2*inv_sr;
                double byr = S.f[5][idx][0]*inv_a*inv_sr,  byi = S.f[5][idx][1]*inv_a*inv_sr;
                double bzr = S.f[6][idx][0]*inv_a*inv_sr,  bzi = S.f[6][idx][1]*inv_a*inv_sr;
                double b2 = 0.5 * w * (bxr*bxr + bxi*bxi + byr*byr + byi*byi + bzr*bzr + bzi*bzi);
                double et = u2 + b2;
                if (i == 0) E_2d += et;
                if (std::abs(kpx) > std::hypot(kpy, kpz)) E_qpar += et;
            }
        }
    }

    // 2. 3-Point Local-Mean-Field Structure Functions + Wang et al. (2016) Directional-Stability Conditioning!
    // Sample 120,000 random 3D point-triples (x - ell/2, x, x + ell/2) across integer grid lags d in {1, 2, 3, 4, 6, 8, 12}
    // along physical directions spanning parallel (along x) and perpendicular (y, z) and oblique diagonals!
    double dx_p = G.Lx / N, dy_p = (G.Ly * a) / N, dz_p = (G.Lz * a) / N;
    // Direction vectors (ix, iy, iz) covering parallel, oblique, and perpendicular in physical space
    std::vector<std::array<int, 3>> dirs = {
        {1,0,0}, {0,1,0}, {0,0,1}, {1,1,0}, {1,-1,0}, {1,0,1}, {1,0,-1},
        {0,1,1}, {0,1,-1}, {2,1,0}, {2,0,1}, {3,1,0}, {3,0,1}, {1,2,0}, {1,0,2}
    };
    // Outer-scale directional stability: precompute low-pass B (|k| <= 2) to separate outer-scale
    // field-line wander from scale-local eddy amplitude (Theorem 4 scale-independent stability remedy!)
    std::vector<double> Blpx(Ntot), Blpy(Ntot), Blpz(Ntot);
    for (int comp = 0; comp < 3; ++comp) {
        double bs = (comp == 0) ? inv_a2 : inv_a;
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < G.Nx; ++i)
            for (int j = 0; j < G.Ny; ++j)
                for (int k = 0; k < G.Nzc; ++k) {
                    size_t idx = ((size_t)i * G.Ny + j) * G.Nzc + k;
                    double k2 = G.kx[i]*G.kx[i] + G.ky[j]*G.ky[j] + G.kz[k]*G.kz[k];
                    if (k2 <= 4.1) { W.c1[idx][0] = S.f[4+comp][idx][0]*bs; W.c1[idx][1] = S.f[4+comp][idx][1]*bs; }
                    else { W.c1[idx][0] = 0.0; W.c1[idx][1] = 0.0; }
                }
        G.c2r(W.c1, (comp==0 ? Blpx.data() : (comp==1 ? Blpy.data() : Blpz.data())), W.work);
    }

    // cut_idx 0..3 = fixed scale-local cuts (10, 20, 45, 180 deg); cut_idx 4 = outer-scale cut (dth_outer <= 20 deg)
    double cut_degs[5] = {10.0, 20.0, 45.0, 180.0, -20.0};
    double cut_rads[5]; for (int c = 0; c < 5; ++c) cut_rads[c] = std::abs(cut_degs[c]) * PI / 180.0;

    // Bin physical lag ell_phys into 8 log-spaced bins from dx_p to 0.45 * Lx
    const int NL = 8;
    double lmin = dx_p * 0.95, lmax = 0.48 * G.Lx;
    double dl_log = (std::log(lmax) - std::log(lmin)) / NL;

    // Accumulators: [cut 0..4][mode_filter (0=all, 1=clean_Alfv)][lag_bin]
    struct SFBin {
        double sp_par = 0, sm_par = 0, sb_par = 0, np_par = 0;
        double sp_perp = 0, sm_perp = 0, sb_perp = 0, sinth_perp = 0, np_perp = 0;
    };
    SFBin bins[5][2][NL];

    std::mt19937_64 rng(P.seed + (int)std::lround(a * 100));
    const int N_SAMPLES = 150000;
    int max_step = std::max(1, N / 4);

    // Parallelize over thread-local RNGs
    #pragma omp parallel
    {
        std::mt19937_64 trng(P.seed + 997 * omp_get_thread_num() + (int)std::lround(a * 100));
        SFBin lbins[5][2][NL];
        #pragma omp for schedule(static)
        for (int s = 0; s < N_SAMPLES; ++s) {
            int ix = trng() % N, iy = trng() % N, iz = trng() % N;
            const auto& dv = dirs[trng() % dirs.size()];
            int mult = 1 + (trng() % max_step);
            // Half-step so 3-point stencil is (x - h, x, x + h) with total lag 2*h!
            int hx = dv[0] * mult, hy = dv[1] * mult, hz = dv[2] * mult;
            double lx = 2.0 * hx * dx_p, ly = 2.0 * hy * dy_p, lz = 2.0 * hz * dz_p;
            double ell = std::sqrt(lx*lx + ly*ly + lz*lz);
            if (ell < lmin || ell >= lmax) continue;
            int lb = (int)std::floor((std::log(ell) - std::log(lmin)) / dl_log);
            if (lb < 0 || lb >= NL) continue;

            auto wrap = [&](int q) { int r = q % N; return (r < 0) ? (r + N) : r; };
            size_t i0 = ((size_t)ix * N + iy) * N + iz;
            size_t im = ((size_t)wrap(ix - hx) * N + wrap(iy - hy)) * N + wrap(iz - hz);
            size_t ip = ((size_t)wrap(ix + hx) * N + wrap(iy + hy)) * N + wrap(iz + hz);

            // 3-point weighted local mean magnetic field B_loc = 0.25*Bm + 0.5*B0 + 0.25*Bp
            double blx = 0.25*Bx[im] + 0.5*Bx[i0] + 0.25*Bx[ip];
            double bly = 0.25*By[im] + 0.5*By[i0] + 0.25*By[ip];
            double blz = 0.25*Bz[im] + 0.5*Bz[i0] + 0.25*Bz[ip];
            double blm = std::sqrt(blx*blx + bly*bly + blz*blz);
            if (blm < 1e-12) continue;

            // Angle theta between separation vector ell and B_loc
            double cos_th = std::abs((lx*blx + ly*bly + lz*blz) / (ell * blm));
            cos_th = std::min(1.0, cos_th);
            double th_deg = std::acos(cos_th) * 180.0 / PI;
            bool is_par = (th_deg <= 20.0);
            bool is_perp = (th_deg >= 70.0);
            if (!is_par && !is_perp) continue;

            // Wang+16 directional stability: max angular wander across the 3-point stencil!
            auto ang = [](double ax, double ay, double az, double bx, double by, double bz) {
                double ma = std::sqrt(ax*ax + ay*ay + az*az), mb = std::sqrt(bx*bx + by*by + bz*bz);
                if (ma < 1e-12 || mb < 1e-12) return PI;
                double c = std::clamp((ax*bx + ay*by + az*bz) / (ma * mb), -1.0, 1.0);
                return std::acos(c);
            };
            double dth = std::max({
                ang(Bx[im], By[im], Bz[im], blx, bly, blz),
                ang(Bx[ip], By[ip], Bz[ip], blx, bly, blz),
                ang(Bx[im], By[im], Bz[im], Bx[ip], By[ip], Bz[ip])
            });
            // Scale-independent outer-scale wander (angle of low-pass B_outer from B0 at center x0)
            double dth_outer = ang(Blpx[i0], Blpy[i0], Blpz[i0], b0x, b0y, b0z);

            // Increments across (ip - im)
            double dzpx = zpx[ip] - zpx[im], dzpy = zpy[ip] - zpy[im], dzpz = zpz[ip] - zpz[im];
            double dzmx = zmx[ip] - zmx[im], dzmy = zmy[ip] - zmy[im], dzmz = zmz[ip] - zmz[im];
            double dux = W.ux[ip] - W.ux[im], duy = W.uy[ip] - W.uy[im], duz = W.uz[ip] - W.uz[im];
            double dBx = Bx[ip] - Bx[im], dBy = By[ip] - By[im], dBz = Bz[ip] - Bz[im];

            double dp2 = dzpx*dzpx + dzpy*dzpy + dzpz*dzpz;
            double dm2 = dzmx*dzmx + dzmy*dzmy + dzmz*dzmz;
            double dB2 = dBx*dBx + dBy*dBy + dBz*dBz;
            double du2 = dux*dux + duy*duy + duz*duz;
            double db2_alf = dB2 * inv_sr * inv_sr;

            // Compressibility & nonpropagating structure flags on increment
            double dBmag = std::abs(bmag[ip] - bmag[im]);
            double comp_B = dBmag / std::max(std::sqrt(dB2), 1e-12);
            double comp_rho = std::abs(rho[ip] - rho[im]) / rho_bar;
            double sr_inc = (du2 - db2_alf) / std::max(du2 + db2_alf, 1e-20);
            bool clean_alf = (comp_B < 0.25) && (comp_rho < 0.15) && (std::abs(sr_inc) < 0.55);

            // Dynamic alignment sin(theta_ell) between dz^+ and dz^-
            double sin_th = 0.0;
            if (is_perp && dp2 > 1e-20 && dm2 > 1e-20) {
                double cx = dzpy*dzmz - dzpz*dzmy;
                double cy = dzpz*dzmx - dzpx*dzmz;
                double cz = dzpx*dzmy - dzpy*dzmx;
                sin_th = std::sqrt(cx*cx + cy*cy + cz*cz) / std::sqrt(dp2 * dm2);
            }

            for (int ci = 0; ci < 5; ++ci) {
                bool ok_c = (ci < 4) ? (dth <= cut_rads[ci]) : (dth_outer <= cut_rads[ci]);
                if (!ok_c) continue;
                for (int mf = 0; mf <= (clean_alf ? 1 : 0); ++mf) {
                    SFBin& B = lbins[ci][mf][lb];
                    if (is_par) {
                        B.sp_par += dp2; B.sm_par += dm2; B.sb_par += db2_alf; B.np_par += 1.0;
                    } else {
                        B.sp_perp += dp2; B.sm_perp += dm2; B.sb_perp += db2_alf;
                        B.sinth_perp += sin_th; B.np_perp += 1.0;
                    }
                }
            }
        }
        #pragma omp critical
        {
            for (int ci = 0; ci < 5; ++ci)
                for (int mf = 0; mf < 2; ++mf)
                    for (int lb = 0; lb < NL; ++lb) {
                        bins[ci][mf][lb].sp_par += lbins[ci][mf][lb].sp_par;
                        bins[ci][mf][lb].sm_par += lbins[ci][mf][lb].sm_par;
                        bins[ci][mf][lb].sb_par += lbins[ci][mf][lb].sb_par;
                        bins[ci][mf][lb].np_par += lbins[ci][mf][lb].np_par;
                        bins[ci][mf][lb].sp_perp += lbins[ci][mf][lb].sp_perp;
                        bins[ci][mf][lb].sm_perp += lbins[ci][mf][lb].sm_perp;
                        bins[ci][mf][lb].sb_perp += lbins[ci][mf][lb].sb_perp;
                        bins[ci][mf][lb].sinth_perp += lbins[ci][mf][lb].sinth_perp;
                        bins[ci][mf][lb].np_perp += lbins[ci][mf][lb].np_perp;
                    }
        }
    }

    // Write structure-function & directional-stability table
    std::ofstream fsf(prefix + "_sf_" + tag + ".csv");
    fsf << "cut_deg,clean_alf,ell_mid,n_par,n_perp,S2p_par,S2m_par,S2b_par,S2p_perp,S2m_perp,S2b_perp,sin_th_perp,vA_mean\n";
    for (int ci = 0; ci < 5; ++ci) {
        for (int mf = 0; mf < 2; ++mf) {
            for (int lb = 0; lb < NL; ++lb) {
                double ell_m = std::exp(std::log(lmin) + (lb + 0.5) * dl_log);
                const SFBin& B = bins[ci][mf][lb];
                fsf << cut_degs[ci] << "," << mf << "," << std::setprecision(6) << ell_m << ","
                    << (long)B.np_par << "," << (long)B.np_perp << ","
                    << (B.np_par > 0 ? B.sp_par / B.np_par : 0.0) << ","
                    << (B.np_par > 0 ? B.sm_par / B.np_par : 0.0) << ","
                    << (B.np_par > 0 ? B.sb_par / B.np_par : 0.0) << ","
                    << (B.np_perp > 0 ? B.sp_perp / B.np_perp : 0.0) << ","
                    << (B.np_perp > 0 ? B.sm_perp / B.np_perp : 0.0) << ","
                    << (B.np_perp > 0 ? B.sb_perp / B.np_perp : 0.0) << ","
                    << (B.np_perp > 0 ? B.sinth_perp / B.np_perp : 0.0) << ","
                    << vA_mean << "\n";
            }
        }
    }

    // Write summary mode-decomposition JSON/CSV line for this snapshot
    std::ofstream fmod(prefix + "_modes_" + tag + ".csv");
    fmod << "a,Ep,Em,Eu,Eb,sigma_c,sigma_r,dB_over_B0,drho_rms,dBmag_rms,frac_comp_u,frac_2d_E,frac_qpar_E,vA_mean\n";
    double Et = std::max(Ep + Em, 1e-30);
    fmod << std::setprecision(6) << a << "," << Ep << "," << Em << "," << Eu << "," << Eb << ","
         << (Ep - Em) / Et << "," << (Eu - Eb) / Et << ","
         << std::sqrt(2.0 * Eb) / std::max(vA_mean, 1e-30) << ","
         << std::sqrt(drho2) << "," << std::sqrt(dBmag2) << ","
         << E_comp / std::max(E_tot_u, 1e-30) << ","
         << E_2d / std::max(Eu + Eb, 1e-30) << ","
         << E_qpar / std::max(Eu + Eb, 1e-30) << ","
         << vA_mean << "\n";
}

void init_cmhd(const Grid3D& G, const Params& P, MState& S, MWork& W) {
    int N = G.Nx;
    size_t Ntot = G.Ntot;
    // Start in real space with uniform background rho=1, B0=(1,0,0), p0=beta0/2
    double p0 = 0.5 * P.beta0;
    std::fill(W.rho_t, W.rho_t + Ntot, 1.0);
    std::fill(W.ux, W.ux + Ntot, 0.0);
    std::fill(W.uy, W.uy + Ntot, 0.0);
    std::fill(W.uz, W.uz + Ntot, 0.0);
    std::fill(W.Btx, W.Btx + Ntot, 1.0);
    std::fill(W.Bty, W.Bty + Ntot, 0.0);
    std::fill(W.Btz, W.Btz + Ntot, 0.0);
    std::fill(W.p_t, W.p_t + Ntot, p0);

    // Build solenoidal Alfvenic perturbations (in y,z perp to B0x=1) in spectral space
    G.r2c(W.rho_t, S.f[0]); G.r2c(W.ux, S.f[1]); G.r2c(W.uy, S.f[2]); G.r2c(W.uz, S.f[3]);
    G.r2c(W.Btx, S.f[4]); G.r2c(W.Bty, S.f[5]); G.r2c(W.Btz, S.f[6]); G.r2c(W.p_t, S.f[7]);

    std::mt19937_64 rng(P.seed);
    std::normal_distribution<double> N01(0.0, 1.0);
    double r_amp = std::sqrt((1.0 - P.sigma_c0) / std::max(1.0 + P.sigma_c0, 1e-12));

    // Random solenoidal transverse Alfvenic modes in shell kp in [2, 6], |kx| in [1, 3]
    for (int i = 0; i < G.Nx; ++i) {
        double kxv = G.kx[i];
        for (int j = 0; j < G.Ny; ++j) {
            for (int k = 0; k < G.Nzc; ++k) {
                size_t idx = ((size_t)i * G.Ny + j) * G.Nzc + k;
                if (!G.dealias[idx]) continue;
                double kyv = G.ky[j], kzv = G.kz[k];
                double kp = std::hypot(kyv, kzv);
                // Main Alfvenic turbulent shell: kp in [2, 5], |kx| in [1, 3]
                if (kp >= 1.5 && kp <= 5.5 && std::abs(kxv) >= 0.5 && std::abs(kxv) <= 3.5) {
                    double env = std::exp(-0.5 * std::pow((kp - 3.0) / 1.2, 2.0)) / kp;
                    double pp_r = env * N01(rng), pp_i = env * N01(rng);
                    double pm_r = env * r_amp * N01(rng), pm_i = env * r_amp * N01(rng);
                    // Streamfunction in (y,z) plane: f_y = -i*kz*psi, f_z = +i*ky*psi
                    // Outward z^+ = u - b => u = (z^+ + z^-)/2, b = (z^- - z^+)/2
                    double zpy_r =  kzv * pp_i, zpy_i = -kzv * pp_r;
                    double zpz_r = -kyv * pp_i, zpz_i =  kyv * pp_r;
                    double zmy_r =  kzv * pm_i, zmy_i = -kzv * pm_r;
                    double zmz_r = -kyv * pm_i, zmz_i =  kyv * pm_r;
                    S.f[2][idx][0] += 0.5 * (zpy_r + zmy_r); S.f[2][idx][1] += 0.5 * (zpy_i + zmy_i);
                    S.f[3][idx][0] += 0.5 * (zpz_r + zmz_r); S.f[3][idx][1] += 0.5 * (zpz_i + zmz_i);
                    S.f[5][idx][0] += 0.5 * (zmy_r - zpy_r); S.f[5][idx][1] += 0.5 * (zmy_i - zpy_i);
                    S.f[6][idx][0] += 0.5 * (zmz_r - zpz_r); S.f[6][idx][1] += 0.5 * (zmz_i - zpz_i);
                }
            }
        }
    }
    // Enforce exact Hermitian symmetry via c2r -> r2c and rescale dB_rms to P.dB_amp
    for (int c = 1; c <= 6; ++c) { G.c2r(S.f[c], W.r1, W.work); G.r2c(W.r1, S.f[c]); }
    clean_divB(G, S);

    G.c2r(S.f[4], W.Btx, W.work); G.c2r(S.f[5], W.Bty, W.work); G.c2r(S.f[6], W.Btz, W.work);
    double db2 = 0.0;
    for (size_t i = 0; i < Ntot; ++i) db2 += (W.Btx[i]-1.0)*(W.Btx[i]-1.0) + W.Bty[i]*W.Bty[i] + W.Btz[i]*W.Btz[i];
    double scale = P.dB_amp / std::sqrt(std::max(db2 / Ntot, 1e-30));
    for (size_t i = 1; i < G.Nspec; ++i) {
        for (int c = 1; c <= 6; ++c) { S.f[c][i][0] *= scale; S.f[c][i][1] *= scale; }
    }

    // Optional controlled mixture injection (cmhd_mix):
    // (1) Quasi-parallel outward Alfven waves: |kx| in [4, 7], kp in [0, 1.5]
    // (2) Nonpropagating pressure-balanced structures (PBS): kx = 0, kp in [2, 5], d(p + B_x^2/2) = 0, drho/rho0 = -dBx/B0!
    if (P.qpar_amp > 0.0 || P.pbs_amp > 0.0) {
        G.c2r(S.f[0], W.rho_t, W.work); G.c2r(S.f[1], W.ux, W.work); G.c2r(S.f[2], W.uy, W.work); G.c2r(S.f[3], W.uz, W.work);
        G.c2r(S.f[4], W.Btx, W.work); G.c2r(S.f[5], W.Bty, W.work); G.c2r(S.f[6], W.Btz, W.work); G.c2r(S.f[7], W.p_t, W.work);
        double dx = G.Lx / N, dy = G.Ly / N, dz = G.Lz / N;
        for (int i = 0; i < N; ++i) {
            double x = i * dx;
            for (int j = 0; j < N; ++j) {
                double y = j * dy;
                for (int k = 0; k < N; ++k) {
                    double z = k * dz;
                    size_t idx = ((size_t)i * N + j) * N + k;
                    if (P.qpar_amp > 0.0) {
                        // Circularly polarized quasi-parallel outward wave packet (kx=5,6; ky=0,1)
                        double w1 = P.qpar_amp * std::cos(5.0 * x + 0.0 * y);
                        double w2 = P.qpar_amp * std::sin(5.0 * x + 0.0 * y);
                        W.Bty[idx] += w1; W.Btz[idx] += w2;
                        W.uy[idx]  -= w1; W.uz[idx]  -= w2;
                    }
                    if (P.pbs_amp > 0.0) {
                        // Exact 2D kx=0 pressure-balanced magnetic/density structure: dBx = eps*f(y,z), dp = -B0*dBx - 0.5*dBx^2, drho = +2*dBx
                        double s_pbs = P.pbs_amp * (0.7 * std::cos(3.0 * y) * std::cos(2.0 * z) + 0.7 * std::sin(2.0 * y - 4.0 * z));
                        W.Btx[idx] += s_pbs;
                        W.p_t[idx] = std::max(0.05, W.p_t[idx] - s_pbs - 0.5 * s_pbs * s_pbs);
                        W.rho_t[idx] = std::max(0.2, W.rho_t[idx] + 1.5 * s_pbs);
                    }
                }
            }
        }
        G.r2c(W.rho_t, S.f[0]); G.r2c(W.ux, S.f[1]); G.r2c(W.uy, S.f[2]); G.r2c(W.uz, S.f[3]);
        G.r2c(W.Btx, S.f[4]); G.r2c(W.Bty, S.f[5]); G.r2c(W.Btz, S.f[6]); G.r2c(W.p_t, S.f[7]);
        clean_divB(G, S);
    }
}

void run_cmhd_validation(int nthreads) {
    printf("=== COMPRESSIBLE EBM-MHD SOLVER VALIDATION SUITE ===\n");
    Params P; P.N = 32; P.nu4 = 0.0; P.nthreads = nthreads; P.beta0 = 0.5; P.gamma_ad = 5.0 / 3.0;

    // Test 1: Exact nonlinear circularly polarized Alfven wave (A=0.5, a_dot=0)
    {
        P.a_dot = 0.0;
        Grid3D G; G.init(P);
        MState S(G.Nspec), S1(G.Nspec), S2(G.Nspec), rhs(G.Nspec);
        MWork W(G.Ntot, G.Nspec);
        double A = 0.5, kx = 2.0, dx = G.Lx / P.N;
        for (int i = 0; i < P.N; ++i) {
            double x = i * dx;
            for (int j = 0; j < P.N; ++j)
                for (int k = 0; k < P.N; ++k) {
                    size_t idx = ((size_t)i * P.N + j) * P.N + k;
                    W.rho_t[idx] = 1.0; W.p_t[idx] = 0.5 * P.beta0;
                    W.Btx[idx] = 1.0; W.Bty[idx] = A * std::cos(kx * x); W.Btz[idx] = A * std::sin(kx * x);
                    W.ux[idx] = 0.0;  W.uy[idx] = -A * std::cos(kx * x); W.uz[idx] = -A * std::sin(kx * x);
                }
        }
        G.r2c(W.rho_t, S.f[0]); G.r2c(W.ux, S.f[1]); G.r2c(W.uy, S.f[2]); G.r2c(W.uz, S.f[3]);
        G.r2c(W.Btx, S.f[4]); G.r2c(W.Bty, S.f[5]); G.r2c(W.Btz, S.f[6]); G.r2c(W.p_t, S.f[7]);
        double dt = 0.002, t = 0.0, vm = 0.0;
        for (int n = 0; n < 500; ++n) { step_ssprk3(G, P, S, 1.0, dt, S1, S2, rhs, W, vm); t += dt; }
        G.c2r(S.f[5], W.Bty, W.work);
        double err = 0.0;
        for (int i = 0; i < P.N; ++i) {
            double ex = A * std::cos(kx * (i * dx - t));
            err = std::max(err, std::abs(W.Bty[(size_t)i * P.N * P.N] - ex));
        }
        printf("  Test 1 (Exact nonlinear CP Alfven wave A=0.5, t=%.2f): max|dBy| = %.3e\n", t, err);
    }

    // Test 2: Exact oblique fast magnetosonic eigenmode (kx=2, ky=1, beta=0.5, eps=1e-5)
    {
        P.a_dot = 0.0;
        Grid3D G; G.init(P);
        MState S(G.Nspec), S1(G.Nspec), S2(G.Nspec), rhs(G.Nspec);
        MWork W(G.Ntot, G.Nspec);
        double kx = 2.0, ky = 1.0, kmag = std::hypot(kx, ky), th = std::atan2(ky, kx);
        double cs2 = P.gamma_ad * 0.5 * P.beta0, vA2 = 1.0;
        double cf2 = 0.5 * (vA2 + cs2 + std::sqrt((vA2 + cs2)*(vA2 + cs2) - 4.0*vA2*cs2*std::cos(th)*std::cos(th)));
        double cf = std::sqrt(cf2), omega = kmag * cf;
        double eps = 1e-5, dx = G.Lx / P.N, dy = G.Ly / P.N;
        // Exact fast-mode eigenvector for B0=x_hat, k=(kx,ky,0):
        // drho = eps, dp = cs2*eps, ux = (omega/kx)*(1 - vA2*kx^2/omega^2)? Wait:
        // Use exact eigenrelations: rho_hat = eps; uy/ux = (ky/kx)*(omega^2)/(omega^2 - kmag^2*vA2)? Wait:
        // From (-omega)*ux + kx*cs2*rho = 0 => ux = (kx*cs2/omega)*eps!
        // From (-omega)*uy + ky*cs2*rho + (ky*vA2/omega)*(ky*uy - kx*ux?) -> exact:
        // omega^2 * ux = kx*cs2*(kx*ux + ky*uy); omega^2 * uy = ky*cs2*(kx*ux+ky*uy) + vA2*(kmag^2*uy) =>
        // Wait: (k x B0)_z = -ky, Lorentz_y = (i*k x (i*k x (u x B0)))_y = -kmag^2 * vA2 * uy!
        // So (omega^2 - kmag^2*vA2)*uy = ky*cs2*(kx*ux + ky*uy) = ky*cs2*(omega*eps) => uy = ky*cs2*omega*eps / (omega^2 - kmag^2*vA2)!
        double ux_a = (kx * cs2 / omega) * eps;
        double uy_a = (ky * cs2 * omega / (omega * omega - kmag * kmag * vA2)) * eps;
        double bx_a = (+ky * uy_a / omega);
        double by_a = (-kx * uy_a / omega);
        for (int i = 0; i < P.N; ++i)
            for (int j = 0; j < P.N; ++j)
                for (int k = 0; k < P.N; ++k) {
                    size_t idx = ((size_t)i * P.N + j) * P.N + k;
                    double ph = kx * i * dx + ky * j * dy;
                    double c = std::cos(ph);
                    W.rho_t[idx] = 1.0 + eps * c;
                    W.p_t[idx] = 0.5 * P.beta0 + cs2 * eps * c;
                    W.ux[idx] = ux_a * c; W.uy[idx] = uy_a * c; W.uz[idx] = 0.0;
                    W.Btx[idx] = 1.0 + bx_a * c; W.Bty[idx] = by_a * c; W.Btz[idx] = 0.0;
                }
        G.r2c(W.rho_t, S.f[0]); G.r2c(W.ux, S.f[1]); G.r2c(W.uy, S.f[2]); G.r2c(W.uz, S.f[3]);
        G.r2c(W.Btx, S.f[4]); G.r2c(W.Bty, S.f[5]); G.r2c(W.Btz, S.f[6]); G.r2c(W.p_t, S.f[7]);
        double dt = 0.002, t = 0.0, vm = 0.0;
        for (int n = 0; n < 500; ++n) { step_ssprk3(G, P, S, 1.0, dt, S1, S2, rhs, W, vm); t += dt; }
        G.c2r(S.f[0], W.rho_t, W.work);
        double err = 0.0;
        for (int i = 0; i < P.N; ++i)
            for (int j = 0; j < P.N; ++j) {
                double ex = 1.0 + eps * std::cos(kx * i * dx + ky * j * dy - omega * t);
                err = std::max(err, std::abs(W.rho_t[((size_t)i * P.N + j) * P.N] - ex) / eps);
            }
        printf("  Test 2 (Exact oblique fast mode omega=%.5f, t=%.2f): rel err = %.3e\n", omega, t, err);
    }

    // Test 3: Inviscid 3D homogeneous nonlinear energy, cross-helicity & div(B)=0 conservation
    {
        P.a_dot = 0.0; P.dB_amp = 0.2; P.sigma_c0 = 0.6;
        Grid3D G; G.init(P);
        MState S(G.Nspec), S1(G.Nspec), S2(G.Nspec), rhs(G.Nspec);
        MWork W(G.Ntot, G.Nspec);
        init_cmhd(G, P, S, W);
        auto get_inv = [&]() {
            G.c2r(S.f[0], W.rho_t, W.work); G.c2r(S.f[1], W.ux, W.work); G.c2r(S.f[2], W.uy, W.work); G.c2r(S.f[3], W.uz, W.work);
            G.c2r(S.f[4], W.Btx, W.work); G.c2r(S.f[5], W.Bty, W.work); G.c2r(S.f[6], W.Btz, W.work); G.c2r(S.f[7], W.p_t, W.work);
            double E = 0, Hc = 0;
            for (size_t i = 0; i < G.Ntot; ++i) {
                double u2 = W.ux[i]*W.ux[i] + W.uy[i]*W.uy[i] + W.uz[i]*W.uz[i];
                double B2 = W.Btx[i]*W.Btx[i] + W.Bty[i]*W.Bty[i] + W.Btz[i]*W.Btz[i];
                E += 0.5*W.rho_t[i]*u2 + 0.5*B2 + W.p_t[i]/(P.gamma_ad - 1.0);
                Hc += W.ux[i]*W.Btx[i] + W.uy[i]*W.Bty[i] + W.uz[i]*W.Btz[i];
            }
            double max_divB = 0.0;
            for (int i = 0; i < G.Nx; ++i)
                for (int j = 0; j < G.Ny; ++j)
                    for (int k = 0; k < G.Nzc; ++k) {
                        size_t idx = ((size_t)i * G.Ny + j) * G.Nzc + k;
                        double dr = G.kx[i]*S.f[4][idx][0] + G.ky[j]*S.f[5][idx][0] + G.kz[k]*S.f[6][idx][0];
                        double di = G.kx[i]*S.f[4][idx][1] + G.ky[j]*S.f[5][idx][1] + G.kz[k]*S.f[6][idx][1];
                        max_divB = std::max(max_divB, std::hypot(dr, di));
                    }
            return std::array<double, 3>{E / G.Ntot, Hc / G.Ntot, max_divB};
        };
        auto i0 = get_inv();
        double dt = 0.002, vm = 0.0;
        for (int n = 0; n < 150; ++n) step_ssprk3(G, P, S, 1.0, dt, S1, S2, rhs, W, vm);
        auto i1 = get_inv();
        printf("  Test 3 (Inviscid 3D MHD): dE/E=%.3e, dHc/Hc=%.3e, max|divB|=%.3e\n",
               std::abs(i1[0]-i0[0])/i0[0], std::abs(i1[1]-i0[1])/std::max(std::abs(i0[1]),1e-12), i1[2]);
    }
}

std::vector<double> parse_csv_list(const std::string& s) {
    std::vector<double> v; size_t p = 0;
    while (p < s.size()) {
        size_t c = s.find(',', p);
        std::string tok = (c == std::string::npos) ? s.substr(p) : s.substr(p, c - p);
        if (!tok.empty()) v.push_back(std::stod(tok));
        if (c == std::string::npos) break; p = c + 1;
    }
    return v;
}

int main(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() { return (i + 1 < argc) ? std::string(argv[++i]) : std::string(""); };
        if (k == "--mode") P.mode = next();
        else if (k == "--N") P.N = std::stoi(next());
        else if (k == "--beta0") P.beta0 = std::stod(next());
        else if (k == "--adot") P.a_dot = std::stod(next());
        else if (k == "--aend") P.a_end = std::stod(next());
        else if (k == "--ic") P.ic = next();
        else if (k == "--dB") P.dB_amp = std::stod(next());
        else if (k == "--sc0") P.sigma_c0 = std::stod(next());
        else if (k == "--qpar") P.qpar_amp = std::stod(next());
        else if (k == "--pbs") P.pbs_amp = std::stod(next());
        else if (k == "--nu4") P.nu4 = std::stod(next());
        else if (k == "--dtfac") P.dt_fac = std::stod(next());
        else if (k == "--seed") P.seed = std::stoi(next());
        else if (k == "--threads") P.nthreads = std::stoi(next());
        else if (k == "--out") P.out_prefix = next();
        else if (k == "--snapa") P.snap_a_list = next();
    }

    omp_set_num_threads(P.nthreads);
    fftw_init_threads();
    fftw_plan_with_nthreads(P.nthreads);

    if (P.mode == "validate") {
        run_cmhd_validation(P.nthreads);
        fftw_cleanup_threads();
        return 0;
    }

    Grid3D G; G.init(P);
    MState S(G.Nspec), S1(G.Nspec), S2(G.Nspec), rhs(G.Nspec);
    MWork W(G.Ntot, G.Nspec);
    init_cmhd(G, P, S, W);

    std::vector<double> snaps = parse_csv_list(P.snap_a_list);
    size_t next_snap = 0;

    std::ofstream fts(P.out_prefix + "_ts.csv");
    fts << "step,t,a,Ep,Em,Eu,Eb,sigma_c,sigma_r,dB_over_B0,drho_rms,dBmag_rms\n";

    double t = 0.0, a = 1.0, vmax = 2.0, dx = G.Lx / P.N;
    double tw0 = omp_get_wtime();

    for (int step = 0; step <= 200000; ++step) {
        if (step % P.diag_every == 0) {
            G.c2r(S.f[0], W.rho_t, W.work); G.c2r(S.f[1], W.ux, W.work); G.c2r(S.f[2], W.uy, W.work); G.c2r(S.f[3], W.uz, W.work);
            G.c2r(S.f[4], W.Btx, W.work); G.c2r(S.f[5], W.Bty, W.work); G.c2r(S.f[6], W.Btz, W.work);
            double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a;
            double rb = 0, b0x = 0, bmb = 0;
            for (size_t i = 0; i < G.Ntot; ++i) {
                rb += W.rho_t[i] * inv_a2; b0x += W.Btx[i] * inv_a2;
                bmb += std::sqrt(W.Btx[i]*W.Btx[i]*inv_a2*inv_a2 + W.Bty[i]*W.Bty[i]*inv_a2 + W.Btz[i]*W.Btz[i]*inv_a2);
            }
            rb /= G.Ntot; b0x /= G.Ntot; bmb /= G.Ntot;
            double isr = 1.0 / std::sqrt(rb);
            double Ep = 0, Em = 0, Eu = 0, Eb = 0, dr2 = 0, dm2 = 0;
            for (size_t i = 0; i < G.Ntot; ++i) {
                double bx = W.Btx[i]*inv_a2, by = W.Bty[i]*inv_a, bz = W.Btz[i]*inv_a;
                double dbx = (bx - b0x)*isr, dby = by*isr, dbz = bz*isr;
                double zpx = W.ux[i]-dbx, zpy = W.uy[i]-dby, zpz = W.uz[i]-dbz;
                double zmx = W.ux[i]+dbx, zmy = W.uy[i]+dby, zmz = W.uz[i]+dbz;
                Ep += 0.25*(zpx*zpx+zpy*zpy+zpz*zpz); Em += 0.25*(zmx*zmx+zmy*zmy+zmz*zmz);
                Eu += 0.5*(W.ux[i]*W.ux[i]+W.uy[i]*W.uy[i]+W.uz[i]*W.uz[i]); Eb += 0.5*(dbx*dbx+dby*dby+dbz*dbz);
                double dr = (W.rho_t[i]*inv_a2 - rb)/rb;
                double bm = std::sqrt(bx*bx+by*by+bz*bz);
                double dm = (bm - bmb)/std::max(bmb, 1e-30);
                dr2 += dr*dr; dm2 += dm*dm;
            }
            Ep /= G.Ntot; Em /= G.Ntot; Eu /= G.Ntot; Eb /= G.Ntot; dr2 /= G.Ntot; dm2 /= G.Ntot;
            double Et = std::max(Ep + Em, 1e-30);
            fts << step << "," << std::setprecision(6) << t << "," << a << ","
                << Ep << "," << Em << "," << Eu << "," << Eb << ","
                << (Ep-Em)/Et << "," << (Eu-Eb)/Et << ","
                << std::sqrt(2.0*Eb) / std::max(b0x * isr, 1e-30) << ","
                << std::sqrt(dr2) << "," << std::sqrt(dm2) << "\n";
        }

        while (next_snap < snaps.size() && a >= snaps[next_snap] - 1e-9) {
            char buf[32]; snprintf(buf, sizeof(buf), "a%.2f", snaps[next_snap]);
            run_cmhd_diagnostics(G, P, S, a, W, P.out_prefix, std::string(buf));
            next_snap++;
        }

        if (a >= P.a_end) break;
        double dt = P.dt_fac * std::min(P.dt_max, P.cfl * dx / std::max(vmax, 1e-3));
        if (a + P.a_dot * dt > P.a_end) dt = (P.a_end - a) / P.a_dot;
        if (dt <= 1e-12) break;
        step_ssprk3(G, P, S, a, dt, S1, S2, rhs, W, vmax);
        t += dt; a += P.a_dot * dt;
    }

    printf("[EBM-MHD %s N=%d] Done in %.2fs | final t=%.2f a=%.2f\n",
           P.ic.c_str(), P.N, omp_get_wtime() - tw0, t, a);
    fftw_cleanup_threads();
    return 0;
}
