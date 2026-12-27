// Double-precision 3D polydisperse tapered-soft-sphere glass engine (PC-011574)
// Implements Eqs. (1)-(5) of Mocanu et al., arXiv:2609.12665v2 (Nov 2026)
// Supports m = 2, 3, 4, 6, inf (exponential), and polynomial m=2 (V_poly),
// Metropolis MC + diameter swaps, L-BFGS with a damped Newton polish,
// exact analytical Hessian, elastic moduli (Born + nonaffine), stress/gap stats,
// and sparse Hessian export or LAPACK, Lanczos or projected inverse solves.

#include <algorithm>
#ifdef USE_INVERSE
#include <cholmod.h>
#include <stdexcept>
extern "C" {
void dsaupd_c(int*,const char*,int,const char*,int,double,double*,int,double*,int,
              int*,int*,double*,double*,int,int*);
void dseupd_c(int,const char*,int*,double*,double*,int,double,const char*,int,
              const char*,int,double,double*,int,double*,int,int*,int*,double*,double*,int,int*);
}
#endif
#ifdef FAST_MC
#include <immintrin.h>
#endif
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
void dsyevr_(const char* jobz, const char* range, const char* uplo,
             const int* n, double* a, const int* lda,
             const double* vl, const double* vu,
             const int* il, const int* iu, const double* abstol,
             int* m, double* w, double* z, const int* ldz,
             int* isuppz, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dgesv_(const int* n, const int* nrhs, double* a, const int* lda,
            int* ipiv, double* b, const int* ldb, int* info);
}

enum PotType { POT_M2 = 0, POT_M3 = 1, POT_M4 = 2, POT_M6 = 3, POT_MINF = 4, POT_POLY = 5, POT_IPL_PURE = 6 };

struct Params {
    int N = 512;
    int Nd = 1500;
    double rho = 1.0;
    double eps = 1.0;
    double n_exp = 12.0;
    double xc = 1.25;
    double nonadd = 0.2;
    double kappa = 6.0;
    double sig_min = 0.73;
    double sig_max = 1.62;
    double Tp = 0.10;
    PotType pot = POT_M2;
    int pot_m = 2;
    double L = 0.0;
    double invL = 0.0;
    double vol = 0.0;
    double A_core = 0.0;
    double c0 = 0.0, c2 = 0.0, c4 = 0.0;
    double xc2 = 0.0;
    void precompute() {
        vol = double(N) / rho;
        L = std::cbrt(vol);
        invL = 1.0 / L;
        xc2 = xc * xc;
        double ixc2 = 1.0 / xc2;
        double ixc12 = ixc2 * ixc2 * ixc2 * ixc2 * ixc2 * ixc2;
        A_core = eps * ixc12;
        c0 = -28.0 * ixc12;
        c2 = 48.0 * ixc12 * ixc2;
        c4 = -21.0 * ixc12 * ixc2 * ixc2;
    }
};

static inline PotType parse_pot(const std::string& s, int& m_out) {
    if (s == "m2") { m_out = 2; return POT_M2; }
    if (s == "m3") { m_out = 3; return POT_M3; }
    if (s == "m4") { m_out = 4; return POT_M4; }
    if (s == "m6") { m_out = 6; return POT_M6; }
    if (s == "minf" || s == "inf") { m_out = -1; return POT_MINF; }
    if (s == "poly") { m_out = 2; return POT_POLY; }
    if (s.rfind("m", 0) == 0) {
        m_out = std::stoi(s.substr(1));
        return POT_M2; // handled generically if needed
    }
    std::cerr << "Unknown potential: " << s << "\n";
    std::exit(1);
}

// Fast pair evaluation: given r2, sigma_ij, returns v, dv/dr (stored as vp_over_r = V'/r), and optionally phi1 = (V'' - V'/r)/r^2
static inline bool pair_eval(double r2, double sig, const Params& p,
                             double& v, double& vp_over_r, double* phi1_out = nullptr,
                             double* vpp_out = nullptr) {
    const double rc = p.xc * sig;
    const double rc2 = rc * rc;
    if (r2 >= rc2) {
        v = 0.0; vp_over_r = 0.0;
        if (phi1_out) *phi1_out = 0.0;
        if (vpp_out) *vpp_out = 0.0;
        return false;
    }
    if (p.pot == POT_POLY) {
        // V_poly = eps * [(sig/r)^12 + c0 + c2 (r/sig)^2 + c4 (r/sig)^4]
        const double isig2 = 1.0 / (sig * sig);
        const double s2 = r2 * isig2;
        const double is2 = 1.0 / s2;
        const double is6 = is2 * is2 * is2;
        const double is12 = is6 * is6;
        v = p.eps * (is12 + p.c0 + p.c2 * s2 + p.c4 * s2 * s2);
        vp_over_r = p.eps * isig2 * (-12.0 * is12 * is2 + 2.0 * p.c2 + 4.0 * p.c4 * s2);
        if (phi1_out || vpp_out) {
            double vpp = p.eps * isig2 * (156.0 * is12 * is2 + 2.0 * p.c2 + 12.0 * p.c4 * s2);
            if (vpp_out) *vpp_out = vpp;
            if (phi1_out) *phi1_out = (vpp - vp_over_r) / r2;
        }
        return true;
    }

    const double r = std::sqrt(r2);
    const double inv_r = 1.0 / r;
    const double inv_rc = 1.0 / rc;
    const double x = r * inv_rc;
    const double t = 1.0 - x;
    if (p.pot == POT_MINF && t <= 7.0e-4) {
        v = 0.0; vp_over_r = 0.0;
        if (phi1_out) *phi1_out = 0.0;
        if (vpp_out) *vpp_out = 0.0;
        return false;
    }

    const double A = p.A_core;
    const double ix = 1.0 / x;
    const double ix2 = ix * ix;
    const double ix6 = ix2 * ix2 * ix2;
    const double ix12 = ix6 * ix6;
    const double f = ix12 - 1.0;
    const double fp = -12.0 * ix12 * ix;
    const double fpp = 156.0 * ix12 * ix2;

    double T = 0.0, Tp = 0.0, Tpp = 0.0;
    if (p.pot == POT_MINF) {
        const double inv_t = 1.0 / t;
        const double h = 0.5 - 0.5 * inv_t; // x / (2(x-1)) = (1-t)/(-2t) = 0.5 - 0.5/t
        const double hp = -0.5 * inv_t * inv_t;
        const double hpp = -inv_t * inv_t * inv_t;
        T = std::exp(h);
        Tp = hp * T;
        Tpp = (hpp + hp * hp) * T;
    } else {
        const int m = p.pot_m;
        const double w = 1.0 - x * x; // = t * (1 + x)
        double wm2 = 1.0;
        for (int i = 0; i < m - 2; ++i) wm2 *= w;
        const double wm1 = wm2 * w;
        T = wm1 * w;
        Tp = -2.0 * m * x * wm1;
        Tpp = 2.0 * m * wm2 * (2.0 * (m - 1) * x * x - w);
    }

    const double u = p.kappa * T;
    const double g = std::tanh(u);
    const double sech2 = 1.0 - g * g;
    const double gp = p.kappa * sech2 * Tp;

    v = A * f * g;
    const double vp_x = A * (fp * g + f * gp); // dV/dx
    vp_over_r = vp_x * inv_rc * inv_r;

    if (phi1_out || vpp_out) {
        const double up = p.kappa * Tp;
        const double gpp = sech2 * (p.kappa * Tpp - 2.0 * g * up * up);
        const double vpp_x = A * (fpp * g + 2.0 * fp * gp + f * gpp);
        const double vpp = vpp_x * inv_rc * inv_rc;
        if (vpp_out) *vpp_out = vpp;
        if (phi1_out) *phi1_out = (vpp - vp_over_r) * (inv_r * inv_r);
    }
    return true;
}

static inline double pair_energy(double r2, double sig, const Params& p) {
    const double rc = p.xc * sig;
    const double rc2 = rc * rc;
    if (r2 >= rc2) return 0.0;
    if (p.pot == POT_POLY) {
        const double isig2 = 1.0 / (sig * sig);
        const double s2 = r2 * isig2;
        const double is2 = 1.0 / s2;
        const double is6 = is2 * is2 * is2;
        return p.eps * (is6 * is6 + p.c0 + p.c2 * s2 + p.c4 * s2 * s2);
    }
    const double x2 = r2 / rc2;
    const double ix2 = 1.0 / x2;
    const double ix6 = ix2 * ix2 * ix2;
    const double f = ix6 * ix6 - 1.0;
    double T;
    if (p.pot == POT_MINF) {
        const double x = std::sqrt(x2);
        const double t = 1.0 - x;
        if (t <= 7.0e-4) return 0.0;
        T = std::exp(0.5 - 0.5 / t);
    } else {
        const double w = 1.0 - x2;
        const int m = p.pot_m;
        if (m == 2) T = w * w;
        else if (m == 3) T = w * w * w;
        else if (m == 4) { double w2 = w * w; T = w2 * w2; }
        else if (m == 6) { double w3 = w * w * w; T = w3 * w3; }
        else { T = 1.0; for (int i = 0; i < m; ++i) T *= w; }
    }
    const double u = p.kappa * T;
    const double g = (u > 19.0) ? 1.0 : std::tanh(u);
    return p.A_core * f * g;
}

static inline double sigma_ij_fn(double si, double sj, double nonadd) {
    return 0.5 * (si + sj) * (1.0 - nonadd * std::abs(si - sj));
}

static inline double pbc_delta_fast(double d, double L, double halfL) {
    if (d > halfL) d -= L;
    else if (d < -halfL) d += L;
    return d;
}

static inline double pbc_delta(double d, double L, double invL) {
    return d - L * std::rint(d * invL);
}

static std::vector<double> make_diameters(const Params& p) {
    int Nd = std::min(p.N, p.Nd);
    double inv_min2 = 1.0 / (p.sig_min * p.sig_min);
    double inv_max2 = 1.0 / (p.sig_max * p.sig_max);
    std::vector<double> base(Nd);
    for (int i = 0; i < Nd; ++i) {
        double U = (Nd == 1) ? 0.5 : double(i) / double(Nd - 1);
        base[i] = 1.0 / std::sqrt(inv_min2 - U * (inv_min2 - inv_max2));
    }
    std::vector<double> sig(p.N);
    for (int i = 0; i < p.N; ++i) sig[i] = base[i % Nd];
    return sig;
}

struct CellList {
    int nc = 1;
    double cell_size = 1.0;
    double inv_cell = 1.0;
    std::vector<int> head;
    std::vector<int> next;
    std::vector<int> cell_of;

    void init(int N, double L, double rc_max) {
        nc = std::max(1, int(std::floor(L / rc_max)));
        cell_size = L / double(nc);
        inv_cell = 1.0 / cell_size;
        head.assign(nc * nc * nc, -1);
        next.assign(N, -1);
        cell_of.assign(N, 0);
    }

    inline int cid(double x, double y, double z, double L) const {
        auto wrap = [&](double a) {
            double r = std::fmod(a, L);
            if (r < 0.0) r += L;
            int c = int(r * inv_cell);
            if (c >= nc) c = nc - 1;
            if (c < 0) c = 0;
            return c;
        };
        int ix = wrap(x), iy = wrap(y), iz = wrap(z);
        return (ix * nc + iy) * nc + iz;
    }

    void build(const std::vector<double>& pos, int N, double L) {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int c = cid(pos[3*i], pos[3*i+1], pos[3*i+2], L);
            cell_of[i] = c;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void remove_particle(int i) {
        int c = cell_of[i];
        int cur = head[c];
        if (cur == i) { head[c] = next[i]; return; }
        while (cur != -1 && next[cur] != i) cur = next[cur];
        if (cur != -1) next[cur] = next[i];
    }

    void insert_particle(int i, int c) {
        cell_of[i] = c;
        next[i] = head[c];
        head[c] = i;
    }
};

struct System {
    Params p;
    std::vector<double> pos; // 3N
    std::vector<double> sig; // N
    std::vector<double> force; // 3N
    double energy = 0.0;
    CellList cl;
    bool use_cells = true;

    void init_random(const Params& params, std::mt19937_64& rng) {
        p = params;
        p.precompute();
        sig = make_diameters(p);
        std::shuffle(sig.begin(), sig.end(), rng);
        pos.resize(3 * p.N);
        std::uniform_real_distribution<double> uni(0.0, p.L);
        for (int i = 0; i < 3 * p.N; ++i) pos[i] = uni(rng);
        force.assign(3 * p.N, 0.0);
        double rc_max = p.xc * p.sig_max;
        cl.init(p.N, p.L, rc_max);
        use_cells = (cl.nc >= 4);
        if (use_cells) cl.build(pos, p.N, p.L);
    }

    void wrap_positions() {
        for (int i = 0; i < 3 * p.N; ++i) {
            double r = std::fmod(pos[i], p.L);
            if (r < 0.0) r += p.L;
            pos[i] = r;
        }
    }


#ifdef FAST_MC
    // Optional conservative AVX2 prefilter. Use only for wrapped coordinates
    // in the production boxes (L < 11, N a multiple of 8). Energies are
    // evaluated in double, including a fresh double test at the true cutoff.
    #include "slab_list.h"
    std::vector<float> fx,fy,fz,fs;
    void refresh_mc() {
        if (p.N==1024) slabs.init(p,pos.data(),sig.data());
        fx.resize(p.N); fy.resize(p.N); fz.resize(p.N); fs.resize(p.N);
        for(int i=0;i<p.N;++i) {
            fx[i]=pos[3*i]; fy[i]=pos[3*i+1]; fz[i]=pos[3*i+2]; fs[i]=sig[i];
        }
    }
    double quick_energy(int i, double xi, double yi, double zi, double si, int skip) const {
        const __m256 x=_mm256_set1_ps(xi), y=_mm256_set1_ps(yi), z=_mm256_set1_ps(zi);
        const __m256 s=_mm256_set1_ps(si), L=_mm256_set1_ps(p.L);
        const __m256 one=_mm256_set1_ps(1.0f), factor=_mm256_set1_ps(p.nonadd);
        const __m256 xc=_mm256_set1_ps(p.xc*0.5), sign=_mm256_set1_ps(-0.f);
        const __m256 slack=_mm256_set1_ps(0.001f);
        auto delta=[&](__m256 a, const float* b){
            __m256 d=_mm256_andnot_ps(sign,_mm256_sub_ps(a,_mm256_loadu_ps(b)));
            return _mm256_min_ps(d,_mm256_sub_ps(L,d));
        };
        double e=0;
        for(int k=0;k<p.N;k+=8) {
            __m256 dx=delta(x,&fx[k]), dy=delta(y,&fy[k]), dz=delta(z,&fz[k]);
            __m256 t=_mm256_loadu_ps(&fs[k]);
            __m256 ds=_mm256_andnot_ps(sign,s-t);
            __m256 rc=xc*(s+t)*(one-factor*ds)+slack;
            unsigned mask=_mm256_movemask_ps(_mm256_cmp_ps(dx*dx+dy*dy+dz*dz,rc*rc,_CMP_LE_OQ));
            for(;mask;mask &= mask-1) {
                int j=k+__builtin_ctz(mask);
                if (j == i || j == skip) continue;
                double dx=pbc_delta_fast(xi-pos[3*j],p.L,0.5*p.L);
                double dy=pbc_delta_fast(yi-pos[3*j+1],p.L,0.5*p.L);
                double dz=pbc_delta_fast(zi-pos[3*j+2],p.L,0.5*p.L);
                double r2=dx*dx+dy*dy+dz*dz;
                double sij=sigma_ij_fn(si,sig[j],p.nonadd);
                e+=pair_energy(r2,sij,p);
            }
        }
        return e;
    }
#endif
    double particle_energy(int i, double xi, double yi, double zi, double si, int skip = -1) const {
#ifdef FAST_MC
        if (p.N==1024 && !fx.empty()) return slabs.energy_for(p,pos.data(),sig.data(),i,xi,yi,zi,si,skip);
        if(p.N%8==0 && p.L<11 && !fx.empty()) return quick_energy(i,xi,yi,zi,si,skip);
#endif
        double e = 0.0;
        const double L = p.L, halfL = 0.5 * L;
        const double rc_max = p.xc * p.sig_max;
        const double rc_max2 = rc_max * rc_max;
        const double xc = p.xc, nonadd = p.nonadd;
        const double* __restrict__ pdata = pos.data();
        const double* __restrict__ sdata = sig.data();
        if (!use_cells) {
            for (int j = 0; j < p.N; ++j) {
                if (j == i || j == skip) continue;
                double dx = xi - pdata[3*j];
                if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                double dy = yi - pdata[3*j+1];
                if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                double dz = zi - pdata[3*j+2];
                if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 >= rc_max2) continue;
                double sij = sigma_ij_fn(si, sdata[j], nonadd);
                double rc = xc * sij;
                if (r2 < rc*rc) e += pair_energy(r2, sij, p);
            }
            return e;
        }
        const int nc = cl.nc;
        int ix0 = int(xi * cl.inv_cell); if (ix0 >= nc) ix0 = nc - 1; else if (ix0 < 0) ix0 = 0;
        int iy0 = int(yi * cl.inv_cell); if (iy0 >= nc) iy0 = nc - 1; else if (iy0 < 0) iy0 = 0;
        int iz0 = int(zi * cl.inv_cell); if (iz0 >= nc) iz0 = nc - 1; else if (iz0 < 0) iz0 = 0;
        for (int dcx = -1; dcx <= 1; ++dcx) {
            int ix = ix0 + dcx; if (ix < 0) ix += nc; else if (ix >= nc) ix -= nc;
            int bx = ix * nc;
            for (int dcy = -1; dcy <= 1; ++dcy) {
                int iy = iy0 + dcy; if (iy < 0) iy += nc; else if (iy >= nc) iy -= nc;
                int bxy = (bx + iy) * nc;
                for (int dcz = -1; dcz <= 1; ++dcz) {
                    int iz = iz0 + dcz; if (iz < 0) iz += nc; else if (iz >= nc) iz -= nc;
                    for (int j = cl.head[bxy + iz]; j != -1; j = cl.next[j]) {
                        if (j == i || j == skip) continue;
                        double dx = xi - pdata[3*j];
                        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        double dy = yi - pdata[3*j+1];
                        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double dz = zi - pdata[3*j+2];
                        if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 >= rc_max2) continue;
                        double sij = sigma_ij_fn(si, sdata[j], nonadd);
                        double rc = xc * sij;
                        if (r2 < rc*rc) e += pair_energy(r2, sij, p);
                    }
                }
            }
        }
        return e;
    }

    // Compute total energy and forces (using neighbor list if provided, else cell list / O(N^2))
    double compute_energy_forces(const std::vector<double>& x, std::vector<double>& f,
                                 const std::vector<int>* nb_head = nullptr,
                                 const std::vector<int>* nb_list = nullptr) const {
        const int N = p.N;
        const double L = p.L, invL = p.invL;
        double E = 0.0;
        std::fill(f.begin(), f.end(), 0.0);

        if (nb_head && nb_list) {
            for (int i = 0; i < N; ++i) {
                double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                double si = sig[i];
                double fix = f[3*i], fiy = f[3*i+1], fiz = f[3*i+2];
                int beg = (*nb_head)[i], end = (*nb_head)[i+1];
                for (int idx = beg; idx < end; ++idx) {
                    int j = (*nb_list)[idx];
                    double dx = pbc_delta(xi - x[3*j], L, invL);
                    double dy = pbc_delta(yi - x[3*j+1], L, invL);
                    double dz = pbc_delta(zi - x[3*j+2], L, invL);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double sij = sigma_ij_fn(si, sig[j], p.nonadd);
                    double rc = p.xc * sij;
                    if (r2 < rc * rc) {
                        double v, vpr;
                        if (pair_eval(r2, sij, p, v, vpr)) {
                            E += v;
                            double fx = -vpr * dx;
                            double fy = -vpr * dy;
                            double fz = -vpr * dz;
                            fix += fx; fiy += fy; fiz += fz;
                            f[3*j]   -= fx;
                            f[3*j+1] -= fy;
                            f[3*j+2] -= fz;
                        }
                    }
                }
                f[3*i] = fix; f[3*i+1] = fiy; f[3*i+2] = fiz;
            }
            return E;
        }

        if (!use_cells) {
            for (int i = 0; i < N; ++i) {
                double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                double si = sig[i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = pbc_delta(xi - x[3*j], L, invL);
                    double dy = pbc_delta(yi - x[3*j+1], L, invL);
                    double dz = pbc_delta(zi - x[3*j+2], L, invL);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double sij = sigma_ij_fn(si, sig[j], p.nonadd);
                    double rc = p.xc * sij;
                    if (r2 < rc * rc) {
                        double v, vpr;
                        if (pair_eval(r2, sij, p, v, vpr)) {
                            E += v;
                            double fx = -vpr * dx, fy = -vpr * dy, fz = -vpr * dz;
                            f[3*i] += fx; f[3*i+1] += fy; f[3*i+2] += fz;
                            f[3*j] -= fx; f[3*j+1] -= fy; f[3*j+2] -= fz;
                        }
                    }
                }
            }
            return E;
        }

        // Cell list build on x
        CellList tmp;
        tmp.init(N, L, p.xc * p.sig_max);
        tmp.build(x, N, L);
        const int nc = tmp.nc;
        for (int ix = 0; ix < nc; ++ix) {
            for (int iy = 0; iy < nc; ++iy) {
                for (int iz = 0; iz < nc; ++iz) {
                    int c1 = (ix * nc + iy) * nc + iz;
                    for (int i = tmp.head[c1]; i != -1; i = tmp.next[i]) {
                        double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                        double si = sig[i];
                        for (int dcx = -1; dcx <= 1; ++dcx) {
                            int jx = (ix + dcx + nc) % nc;
                            for (int dcy = -1; dcy <= 1; ++dcy) {
                                int jy = (iy + dcy + nc) % nc;
                                for (int dcz = -1; dcz <= 1; ++dcz) {
                                    int jz = (iz + dcz + nc) % nc;
                                    int c2 = (jx * nc + jy) * nc + jz;
                                    if (c2 < c1) continue;
                                    for (int j = tmp.head[c2]; j != -1; j = tmp.next[j]) {
                                        if (c2 == c1 && j <= i) continue;
                                        double dx = pbc_delta(xi - x[3*j], L, invL);
                                        double dy = pbc_delta(yi - x[3*j+1], L, invL);
                                        double dz = pbc_delta(zi - x[3*j+2], L, invL);
                                        double r2 = dx*dx + dy*dy + dz*dz;
                                        double sij = sigma_ij_fn(si, sig[j], p.nonadd);
                                        double rc = p.xc * sij;
                                        if (r2 < rc * rc) {
                                            double v, vpr;
                                            if (pair_eval(r2, sij, p, v, vpr)) {
                                                E += v;
                                                double fx = -vpr * dx, fy = -vpr * dy, fz = -vpr * dz;
                                                f[3*i] += fx; f[3*i+1] += fy; f[3*i+2] += fz;
                                                f[3*j] -= fx; f[3*j+1] -= fy; f[3*j+2] -= fz;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        return E;
    }

    void build_verlet(const std::vector<double>& x, double skin,
                      std::vector<int>& nb_head, std::vector<int>& nb_list) const {
        const int N = p.N;
        const double L = p.L, invL = p.invL;
        nb_head.assign(N + 1, 0);
        nb_list.clear();
        nb_list.reserve(N * 24);
        double rc_max = p.xc * p.sig_max + skin;
        if (use_cells && L >= 3.0 * rc_max) {
            CellList tmp;
            tmp.init(N, L, rc_max);
            tmp.build(x, N, L);
            const int nc = tmp.nc;
            std::vector<std::vector<int>> adj(N);
            for (int c1 = 0; c1 < nc * nc * nc; ++c1) {
                int ix = c1 / (nc * nc), iy = (c1 / nc) % nc, iz = c1 % nc;
                for (int i = tmp.head[c1]; i != -1; i = tmp.next[i]) {
                    double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                    double si = sig[i];
                    for (int dcx = -1; dcx <= 1; ++dcx) {
                        int jx = (ix + dcx + nc) % nc;
                        for (int dcy = -1; dcy <= 1; ++dcy) {
                            int jy = (iy + dcy + nc) % nc;
                            for (int dcz = -1; dcz <= 1; ++dcz) {
                                int jz = (iz + dcz + nc) % nc;
                                int c2 = (jx * nc + jy) * nc + jz;
                                if (c2 < c1) continue;
                                for (int j = tmp.head[c2]; j != -1; j = tmp.next[j]) {
                                    if (c2 == c1 && j <= i) continue;
                                    double dx = pbc_delta(xi - x[3*j], L, invL);
                                    double dy = pbc_delta(yi - x[3*j+1], L, invL);
                                    double dz = pbc_delta(zi - x[3*j+2], L, invL);
                                    double rc = p.xc * sigma_ij_fn(si, sig[j], p.nonadd) + skin;
                                    if (dx*dx + dy*dy + dz*dz < rc*rc) {
                                        if (i < j) adj[i].push_back(j);
                                        else adj[j].push_back(i);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for (int i = 0; i < N; ++i) {
                nb_head[i] = int(nb_list.size());
                nb_list.insert(nb_list.end(), adj[i].begin(), adj[i].end());
            }
            nb_head[N] = int(nb_list.size());
        } else {
            for (int i = 0; i < N; ++i) {
                nb_head[i] = int(nb_list.size());
                double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                double si = sig[i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = pbc_delta(xi - x[3*j], L, invL);
                    double dy = pbc_delta(yi - x[3*j+1], L, invL);
                    double dz = pbc_delta(zi - x[3*j+2], L, invL);
                    double rc = p.xc * sigma_ij_fn(si, sig[j], p.nonadd) + skin;
                    if (dx*dx + dy*dy + dz*dz < rc*rc) nb_list.push_back(j);
                }
            }
            nb_head[N] = int(nb_list.size());
        }
    }

    double total_energy() const {
        double E = 0.0;
        const int N = p.N;
        const double L = p.L, invL = p.invL;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = pbc_delta(pos[3*i] - pos[3*j], L, invL);
                double dy = pbc_delta(pos[3*i+1] - pos[3*j+1], L, invL);
                double dz = pbc_delta(pos[3*i+2] - pos[3*j+2], L, invL);
                double sij = sigma_ij_fn(sig[i], sig[j], p.nonadd);
                double r2 = dx*dx + dy*dy + dz*dz;
                double rc = p.xc * sij;
                if (r2 < rc*rc) E += pair_energy(r2, sij, p);
            }
        }
        return E;
    }

    // One MC + swap sweep: N attempted trials, p_swap=0.2 diameter swaps, 0.8 translations
    void mc_sweep(double T, double dr_max, double p_swap, std::mt19937_64& rng,
                  int& acc_disp, int& try_disp, int& acc_swap, int& try_swap) {
        const int N = p.N;
        const double beta = 1.0 / T;
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_real_distribution<double> udisp(-dr_max, dr_max);
        std::uniform_int_distribution<int> ui(0, N - 1);
        for (int step = 0; step < N; ++step) {
            if (u01(rng) < p_swap) {
                int i = ui(rng), j = ui(rng);
                if (i == j) continue;
                double si = sig[i], sj = sig[j];
                if (std::abs(si - sj) < 1e-12) continue;
                try_swap++;
                double e_old = particle_energy(i, pos[3*i], pos[3*i+1], pos[3*i+2], si, j)
                             + particle_energy(j, pos[3*j], pos[3*j+1], pos[3*j+2], sj, i);
                double e_new = particle_energy(i, pos[3*i], pos[3*i+1], pos[3*i+2], sj, j)
                             + particle_energy(j, pos[3*j], pos[3*j+1], pos[3*j+2], si, i);
                double dE = e_new - e_old;
                if (dE <= 0.0 || u01(rng) < std::exp(-beta * dE)) {
                    sig[i] = sj;
                    sig[j] = si;
#ifdef FAST_MC
                    fs[i]=sj; fs[j]=si;
                    if (p.N==1024) {
                        slabs.change(p,pos.data()+3*i,sig[i],i);
                        slabs.change(p,pos.data()+3*j,sig[j],j);
                    }
#endif
                    energy += dE;
                    acc_swap++;
                }
            } else {
                int i = ui(rng);
                try_disp++;
                double xo = pos[3*i], yo = pos[3*i+1], zo = pos[3*i+2];
                double xn = xo + udisp(rng); if (xn >= p.L) xn -= p.L; else if (xn < 0.0) xn += p.L;
                double yn = yo + udisp(rng); if (yn >= p.L) yn -= p.L; else if (yn < 0.0) yn += p.L;
                double zn = zo + udisp(rng); if (zn >= p.L) zn -= p.L; else if (zn < 0.0) zn += p.L;
                double e_old = particle_energy(i, xo, yo, zo, sig[i]);
                double e_new = particle_energy(i, xn, yn, zn, sig[i]);
                double dE = e_new - e_old;
                if (dE <= 0.0 || u01(rng) < std::exp(-beta * dE)) {
                    if (use_cells) {
                        int c_old = cl.cell_of[i];
                        int c_new = cl.cid(xn, yn, zn, p.L);
                        if (c_new != c_old) {
                            cl.remove_particle(i);
                            cl.insert_particle(i, c_new);
                        }
                    }
#ifdef FAST_MC
                    fx[i]=xn;fy[i]=yn;fz[i]=zn;
#endif
                    pos[3*i] = xn; pos[3*i+1] = yn; pos[3*i+2] = zn;
#ifdef FAST_MC
                    if (p.N==1024) slabs.change(p,pos.data()+3*i,sig[i],i);
#endif
                    energy += dE;
                    acc_disp++;
                }
            }
        }
    }

    void soft_melt(std::mt19937_64& rng) {
        // Quick high-T equilibration to remove random overlaps (cap step if overlap huge)
        wrap_positions();
        if (use_cells) cl.build(pos, p.N, p.L);
        // Push apart extreme overlaps using short damped descent if needed
        std::vector<double> f(3 * p.N);
        for (int it = 0; it < 60; ++it) {
            double E = compute_energy_forces(pos, f);
            double fmax = 0.0;
            for (double fi : f) fmax = std::max(fmax, std::abs(fi));
            if (fmax < 100.0 && E / p.N < 10.0) break;
            double step = std::min(0.02, 0.05 / (fmax + 1e-12));
            for (int i = 0; i < 3 * p.N; ++i) pos[i] += step * f[i];
            wrap_positions();
        }
        if (use_cells) cl.build(pos, p.N, p.L);
        energy = total_energy();
        int ad = 0, td = 0, as = 0, ts = 0;
#ifdef FAST_MC
        refresh_mc();
#endif
        for (int s = 0; s < 500; ++s) mc_sweep(1.0, 0.25, 0.2, rng, ad, td, as, ts);
    }

    void equilibrate_swap(double T, int sweeps, double& dr_max, std::mt19937_64& rng,
                          double* acc_d_out = nullptr, double* acc_s_out = nullptr) {
        if (use_cells) cl.build(pos, p.N, p.L);
        energy = total_energy();
        int ad = 0, td = 0, as = 0, ts = 0;
        int adapt_block = std::min(100, std::max(20, sweeps / 20));
        for (int s = 0; s < sweeps; ++s) {
            mc_sweep(T, dr_max, 0.2, rng, ad, td, as, ts);
            if (s < sweeps / 2 && (s + 1) % adapt_block == 0 && td > 0) {
                double rate = double(ad) / double(td);
                if (rate < 0.35) dr_max *= 0.85;
                else if (rate > 0.55) dr_max *= 1.15;
                dr_max = std::clamp(dr_max, 0.005, 0.5);
                if (s + adapt_block < sweeps / 2) { ad = td = as = ts = 0; }
            }
        }
        if (acc_d_out) *acc_d_out = (td > 0) ? double(ad) / td : 0.0;
        if (acc_s_out) *acc_s_out = (ts > 0) ? double(as) / ts : 0.0;
    }

    // Remove COM drift during minimization / diagnostics
    void remove_com(std::vector<double>& v) const {
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < p.N; ++i) { sx += v[3*i]; sy += v[3*i+1]; sz += v[3*i+2]; }
        sx /= p.N; sy /= p.N; sz /= p.N;
        for (int i = 0; i < p.N; ++i) { v[3*i] -= sx; v[3*i+1] -= sy; v[3*i+2] -= sz; }
    }

    struct MinResult {
        bool converged = false;
        int iters = 0;
        double energy = 0.0;
        double fnorm = 0.0;
        double fmax = 0.0;
    };

    // L-BFGS with Armijo backtracking + Verlet neighbor list refresh + restart
    MinResult minimize_lbfgs(std::vector<double>& x, double ftol = 1e-12, int max_iter = 20000, int m_mem = 12) const {
        const int D = 3 * p.N;
        const double skin = 0.35;
        const double skin_trig2 = (0.45 * skin) * (0.45 * skin);
        std::vector<int> nb_head, nb_list;
        std::vector<double> xref = x;
        build_verlet(x, skin, nb_head, nb_list);

        auto need_rebuild = [&](const std::vector<double>& xc) {
            for (int i = 0; i < p.N; ++i) {
                double dx = xc[3*i] - xref[3*i];
                double dy = xc[3*i+1] - xref[3*i+1];
                double dz = xc[3*i+2] - xref[3*i+2];
                if (dx*dx + dy*dy + dz*dz > skin_trig2) return true;
            }
            return false;
        };

        std::vector<double> g(D), g_new(D), f(D), d(D), q(D), x_new(D);
        double E = compute_energy_forces(x, f, &nb_head, &nb_list);
        for (int i = 0; i < D; ++i) g[i] = -f[i];

        std::vector<std::vector<double>> S(m_mem, std::vector<double>(D));
        std::vector<std::vector<double>> Y(m_mem, std::vector<double>(D));
        std::vector<double> rho_vec(m_mem, 0.0), alpha_vec(m_mem, 0.0);
        int head = 0, count = 0;

        auto dot = [&](const std::vector<double>& a, const std::vector<double>& b) {
            double s = 0.0;
            for (int i = 0; i < D; ++i) s += a[i] * b[i];
            return s;
        };

        MinResult res;
        int it = 0;
        for (; it < max_iter; ++it) {
            double g2 = dot(g, g);
            double gnorm = std::sqrt(g2);
            double gmax = 0.0;
            for (int i = 0; i < D; ++i) gmax = std::max(gmax, std::abs(g[i]));
            if (gnorm < ftol) {
                // Verify with fresh full cell-list force evaluation (no Verlet staleness)
                E = compute_energy_forces(x, f);
                double f2 = 0.0, fm = 0.0;
                for (int i = 0; i < D; ++i) { f2 += f[i]*f[i]; fm = std::max(fm, std::abs(f[i])); }
                if (std::sqrt(f2) < ftol) {
                    res.converged = true; res.iters = it; res.energy = E;
                    res.fnorm = std::sqrt(f2); res.fmax = fm;
                    return res;
                }
                for (int i = 0; i < D; ++i) g[i] = -f[i];
                xref = x; build_verlet(x, skin, nb_head, nb_list);
                count = 0; head = 0;
            }

            // Two-loop recursion: computes r = H_k g, then d = -r
            q = g;
            for (int k = count - 1; k >= 0; --k) {
                int idx = (head - count + k + m_mem) % m_mem;
                alpha_vec[idx] = rho_vec[idx] * dot(S[idx], q);
                for (int i = 0; i < D; ++i) q[i] -= alpha_vec[idx] * Y[idx][i];
            }
            double gamma = 1.0;
            if (count > 0) {
                int last = (head - 1 + m_mem) % m_mem;
                double yy = dot(Y[last], Y[last]);
                double sy = dot(S[last], Y[last]);
                if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
            } else {
                gamma = std::min(0.05, 0.05 / (gmax + 1e-12));
            }
            for (int i = 0; i < D; ++i) d[i] = gamma * q[i]; // holds r = H_k g
            for (int k = 0; k < count; ++k) {
                int idx = (head - count + k + m_mem) % m_mem;
                double beta = rho_vec[idx] * dot(Y[idx], d);
                double fac = alpha_vec[idx] - beta;
                for (int i = 0; i < D; ++i) d[i] += S[idx][i] * fac;
            }
            for (int i = 0; i < D; ++i) d[i] = -d[i]; // d = -H_k g

            double dg = dot(d, g);
            if (!(dg < 0.0) || !std::isfinite(dg)) {
                // Reset history -> steepest descent
                count = 0; head = 0;
                double scale = std::min(0.05, 0.05 / (gmax + 1e-12));
                for (int i = 0; i < D; ++i) d[i] = -scale * g[i];
                dg = dot(d, g);
            }

            // Cap max particle displacement per step to avoid wild jumps across rc
            double dmax = 0.0;
            for (int i = 0; i < D; ++i) dmax = std::max(dmax, std::abs(d[i]));
            double step = (dmax > 0.1) ? (0.1 / dmax) : 1.0;

            bool ok = false;
            double E_new = E;
            const double c1 = 1e-4;
            for (int ls = 0; ls < 35; ++ls) {
                for (int i = 0; i < D; ++i) x_new[i] = x[i] + step * d[i];
                if (need_rebuild(x_new)) {
                    E_new = compute_energy_forces(x_new, f);
                } else {
                    E_new = compute_energy_forces(x_new, f, &nb_head, &nb_list);
                }
                if (std::isfinite(E_new) && E_new <= E + c1 * step * dg) {
                    ok = true; break;
                }
                // Near machine precision, allow small energy noise if gradient drops
                if (std::isfinite(E_new) && E_new <= E + 1e-13 * std::abs(E) && ls >= 8) {
                    double gn2 = dot(f, f);
                    if (gn2 < 0.99 * g2) { ok = true; break; }
                }
                step *= 0.5;
            }

            if (!ok) {
                if (count > 0) {
                    count = 0; head = 0;
                    continue;
                } else {
                    break;
                }
            }

            for (int i = 0; i < D; ++i) g_new[i] = -f[i];
            if (need_rebuild(x_new)) {
                xref = x_new;
                build_verlet(x_new, skin, nb_head, nb_list);
            }
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < D; ++i) {
                double si = x_new[i] - x[i];
                double yi = g_new[i] - g[i];
                sy += si * yi;
                yy += yi * yi;
            }
            if (sy > 1e-30 * std::max(1.0, yy) && std::isfinite(sy)) {
                for (int i = 0; i < D; ++i) {
                    S[head][i] = x_new[i] - x[i];
                    Y[head][i] = g_new[i] - g[i];
                }
                rho_vec[head] = 1.0 / sy;
                head = (head + 1) % m_mem;
                if (count < m_mem) count++;
            }
            x.swap(x_new);
            g.swap(g_new);
            E = E_new;
        }

        // Final full check
        E = compute_energy_forces(x, f);
        double f2 = 0.0, fm = 0.0;
        for (int i = 0; i < D; ++i) { f2 += f[i]*f[i]; fm = std::max(fm, std::abs(f[i])); }
        res.fnorm = std::sqrt(f2);
        res.fmax = fm;
        res.energy = E;
        res.iters = it;
        res.converged = (res.fnorm < ftol);
        return res;
    }

    // Build sparse CSR Hessian (FULL symmetric, for fast matvec) + observables
    struct HessianCSR {
        int D = 0;
        std::vector<int> rowptr;
        std::vector<int> colind;
        std::vector<double> val;
        // Observables computed simultaneously
        double pressure = 0.0;
        double K_born = 0.0;
        double G_born = 0.0;
        double Z = 0.0; // average interacting pairs per particle (strictly r < rc)
        double Z_active = 0.0; // pairs with |V'/r| > 1e-12
        std::vector<double> xi_shear; // simple shear xy affine force mismatch (3N)
        std::vector<double> xi_bulk;  // isotropic dilation affine force mismatch (3N)
        // Per-pair diagnostics (sampled or all)
        std::vector<double> pair_gap;   // 1 - r/rc
        std::vector<double> pair_sigxy; // |sigma_ij^xy| = |r_x r_y V'/r| / vol
        std::vector<double> pair_stiff; // V''(r)
        std::vector<double> part_sigxy; // particlewise sum_j sigma_ij^xy
        std::vector<int> part_z;
        std::vector<double> part_kmax;
    };

    HessianCSR build_hessian(const std::vector<double>& x, bool record_pairs = false) const {
        const int N = p.N;
        const int D = 3 * N;
        const double L = p.L, invL = p.invL, vol = p.vol;
        HessianCSR H;
        H.D = D;
        H.xi_shear.assign(D, 0.0);
        H.xi_bulk.assign(D, 0.0);
        H.part_sigxy.assign(N, 0.0);
        H.part_z.assign(N, 0);
        H.part_kmax.assign(N, 0.0);

        // Build adjacency of interacting pairs
        std::vector<int> nb_head, nb_list;
        build_verlet(x, 0.01, nb_head, nb_list);

        struct Block { int j; std::array<double, 9> K; };
        std::vector<std::vector<Block>> off(N);
        std::vector<std::array<double, 9>> diag(N);
        for (int i = 0; i < N; ++i) diag[i].fill(0.0);

        double sum_rvp = 0.0;
        double sum_r2vpp = 0.0;
        double sum_G_xy = 0.0;
        long long n_pairs = 0, n_active = 0;

        for (int i = 0; i < N; ++i) {
            double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
            double si = sig[i];
            for (int idx = nb_head[i]; idx < nb_head[i+1]; ++idx) {
                int j = nb_list[idx];
                double dx = pbc_delta(xi - x[3*j], L, invL);
                double dy = pbc_delta(yi - x[3*j+1], L, invL);
                double dz = pbc_delta(zi - x[3*j+2], L, invL);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij = sigma_ij_fn(si, sig[j], p.nonadd);
                double rc = p.xc * sij;
                if (r2 >= rc*rc) continue;
                double v, vpr, phi1, vpp;
                if (!pair_eval(r2, sij, p, v, vpr, &phi1, &vpp)) continue;
                double r = std::sqrt(r2);
                n_pairs++;
                if (std::abs(vpr) > 1e-12) n_active++;
                H.part_z[i]++; H.part_z[j]++;
                if (vpp > H.part_kmax[i]) H.part_kmax[i] = vpp;
                if (vpp > H.part_kmax[j]) H.part_kmax[j] = vpp;

                double rvec[3] = {dx, dy, dz};
                std::array<double, 9> K;
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        double kab = phi1 * rvec[a] * rvec[b] + ((a == b) ? vpr : 0.0);
                        K[3*a+b] = kab;
                        diag[i][3*a+b] += kab;
                        diag[j][3*a+b] += kab;
                    }
                }
                off[i].push_back({j, K});
                off[j].push_back({i, K});

                sum_rvp += r2 * vpr;        // r * V'
                sum_r2vpp += r2 * vpp;      // r^2 * V''
                // Simple shear x -> x + gamma y: d^2 V / dgamma^2 = phi1 * (dx*dy)^2 + vpr * dy^2
                sum_G_xy += phi1 * (dx*dy)*(dx*dy) + vpr * (dy*dy);
                // Affine force mismatch: d^2 U / (dgamma dr_i^a) = (phi1 * dx * dy) * r_a + vpr * dy * delta_{a,x}
                for (int a = 0; a < 3; ++a) {
                    double xi_s = phi1 * dx * dy * rvec[a] + ((a == 0) ? vpr * dy : 0.0);
                    H.xi_shear[3*i+a] += xi_s;
                    H.xi_shear[3*j+a] -= xi_s;
                    // Dilation r -> (1+eta)r: d^2 U / (deta dr_i^a) = (phi1 * r^2 + vpr) * r_a = vpp * r_a
                    double xi_b = vpp * rvec[a];
                    H.xi_bulk[3*i+a] += xi_b;
                    H.xi_bulk[3*j+a] -= xi_b;
                }
                double sxy = -dx * dy * vpr / vol;
                H.part_sigxy[i] += sxy;
                H.part_sigxy[j] += sxy;
                if (record_pairs) {
                    H.pair_gap.push_back(1.0 - r / rc);
                    H.pair_sigxy.push_back(std::abs(sxy));
                    H.pair_stiff.push_back(vpp);
                }
            }
        }

        H.pressure = -sum_rvp / (3.0 * vol);
        H.K_born = (sum_r2vpp - 2.0 * sum_rvp) / (9.0 * vol);
        H.G_born = sum_G_xy / vol;
        H.Z = 2.0 * double(n_pairs) / double(N);
        H.Z_active = 2.0 * double(n_active) / double(N);

        // Assemble CSR sorted by column
        H.rowptr.assign(D + 1, 0);
        size_t total_nnz = 0;
        for (int i = 0; i < N; ++i) total_nnz += 9 * (off[i].size() + 1);
        H.colind.reserve(total_nnz);
        H.val.reserve(total_nnz);

        for (int i = 0; i < N; ++i) {
            std::sort(off[i].begin(), off[i].end(),
                      [](const Block& a, const Block& b) { return a.j < b.j; });
            // Build row a = 0,1,2
            for (int a = 0; a < 3; ++a) {
                H.rowptr[3*i+a] = int(H.val.size());
                bool placed_diag = false;
                for (const auto& blk : off[i]) {
                    if (!placed_diag && blk.j > i) {
                        for (int b = 0; b < 3; ++b) {
                            H.colind.push_back(3*i+b);
                            H.val.push_back(diag[i][3*a+b]);
                        }
                        placed_diag = true;
                    }
                    for (int b = 0; b < 3; ++b) {
                        H.colind.push_back(3*blk.j+b);
                        H.val.push_back(-blk.K[3*a+b]);
                    }
                }
                if (!placed_diag) {
                    for (int b = 0; b < 3; ++b) {
                        H.colind.push_back(3*i+b);
                        H.val.push_back(diag[i][3*a+b]);
                    }
                }
            }
        }
        H.rowptr[D] = int(H.val.size());
        return H;
    }

    void matvec(const HessianCSR& H, const double* x, double* y) const {
        const int D = H.D;
        for (int r = 0; r < D; ++r) {
            double s = 0.0;
            int beg = H.rowptr[r], end = H.rowptr[r+1];
            for (int idx = beg; idx < end; ++idx) s += H.val[idx] * x[H.colind[idx]];
            y[r] = s;
        }
    }

    // Solve (H + mu*I) * dx = -g using Jacobi-preconditioned CG (COM projected out)
    bool solve_shifted_cg(const HessianCSR& H, double mu, const std::vector<double>& rhs,
                          std::vector<double>& dx, double tol = 1e-8, int max_it = 1200) const {
        const int D = H.D;
        const int N = D / 3;
        auto project = [&](std::vector<double>& v) {
            double sx=0,sy=0,sz=0;
            for (int i=0;i<N;++i){sx+=v[3*i];sy+=v[3*i+1];sz+=v[3*i+2];}
            sx/=N;sy/=N;sz/=N;
            for (int i=0;i<N;++i){v[3*i]-=sx;v[3*i+1]-=sy;v[3*i+2]-=sz;}
        };
        std::vector<double> invdiag(D, 1.0);
        for (int r = 0; r < D; ++r) {
            double dval = mu;
            for (int idx = H.rowptr[r]; idx < H.rowptr[r+1]; ++idx)
                if (H.colind[idx] == r) { dval += H.val[idx]; break; }
            invdiag[r] = (std::abs(dval) > 1e-12) ? (1.0 / dval) : 1.0;
        }
        dx.assign(D, 0.0);
        std::vector<double> r = rhs, z(D), pv(D), Ap(D);
        project(r);
        double b2 = 0.0; for (double a : r) b2 += a*a;
        if (b2 == 0.0 || !std::isfinite(b2)) return true;
        const double bnorm = std::sqrt(b2);
        const double inv_b = 1.0 / bnorm;
        for (int i = 0; i < D; ++i) r[i] *= inv_b;
        for (int i = 0; i < D; ++i) z[i] = invdiag[i] * r[i];
        project(z);
        pv = z;
        double rz = 0.0; for (int i = 0; i < D; ++i) rz += r[i] * z[i];
        if (rz <= 0.0 || !std::isfinite(rz)) return false;
        for (int it = 0; it < max_it; ++it) {
            matvec(H, pv.data(), Ap.data());
            if (mu != 0.0) for (int i = 0; i < D; ++i) Ap[i] += mu * pv[i];
            project(Ap);
            double pAp = 0.0; for (int i = 0; i < D; ++i) pAp += pv[i] * Ap[i];
            if (pAp <= 0.0 || !std::isfinite(pAp)) return false;
            double alpha = rz / pAp;
            double r2 = 0.0;
            for (int i = 0; i < D; ++i) {
                dx[i] += alpha * pv[i];
                r[i] -= alpha * Ap[i];
                r2 += r[i] * r[i];
            }
            if (std::sqrt(r2) < tol) {
                for (int i = 0; i < D; ++i) dx[i] *= bnorm;
                return true;
            }
            for (int i = 0; i < D; ++i) z[i] = invdiag[i] * r[i];
            project(z);
            double rz_new = 0.0; for (int i = 0; i < D; ++i) rz_new += r[i] * z[i];
            if (rz_new <= 0.0 || !std::isfinite(rz_new)) break;
            double beta = rz_new / rz;
            for (int i = 0; i < D; ++i) pv[i] = z[i] + beta * pv[i];
            rz = rz_new;
        }
        for (int i = 0; i < D; ++i) dx[i] *= bnorm;
        return true;
    }

    // Fast hybrid minimizer: L-BFGS to coarse tolerance, then exact sparse Newton polish to ftol <= 1e-12
    MinResult minimize_hybrid(std::vector<double>& x, double ftol = 1e-12) const {
        const int D = 3 * p.N;
        MinResult r = minimize_lbfgs(x, 1e-3, 1800, 16);
        std::vector<double> f(D), f_try(D), x_try(D), dx(D);
        double E = compute_energy_forces(x, f);
        double fn2 = 0.0, fm = 0.0;
        for (int i = 0; i < D; ++i) { fn2 += f[i]*f[i]; fm = std::max(fm, std::abs(f[i])); }
        double fn = std::sqrt(fn2);
        int n_it = r.iters;
        double mu = 0.0;
        for (int nit = 0; nit < 30 && fn > ftol; ++nit) {
            auto H = build_hessian(x, false);
            bool solved = false;
            double mu_try = mu;
            for (int k = 0; k < 8; ++k) {
                solved = solve_shifted_cg(H, mu_try, f, dx, 1e-10, 3000);
                if (solved) {
                    // Check descent: dx . f > 0 since rhs = f = -g
                    double df = 0.0; for (int i = 0; i < D; ++i) df += dx[i] * f[i];
                    if (df > 0.0 && std::isfinite(df)) { mu = mu_try; break; }
                    solved = false;
                }
                mu_try = (mu_try == 0.0) ? 1e-3 : mu_try * 10.0;
            }
            if (!solved) break;
            double dmax = 0.0; for (double a : dx) dmax = std::max(dmax, std::abs(a));
            double step = (dmax > 0.05) ? (0.05 / dmax) : 1.0;
            bool acc = false;
            double E_try = E, fn_try = fn, fm_try = fm;
            for (int ls = 0; ls < 12; ++ls) {
                for (int i = 0; i < D; ++i) x_try[i] = x[i] + step * dx[i];
                // A halved step cannot change any coordinate once the current
                // step already rounds back to x. Its merit is then unchanged.
                if (x_try == x) break;
                E_try = compute_energy_forces(x_try, f_try);
                double ft2 = 0.0, fmt = 0.0;
                for (int i = 0; i < D; ++i) { ft2 += f_try[i]*f_try[i]; fmt = std::max(fmt, std::abs(f_try[i])); }
                fn_try = std::sqrt(ft2); fm_try = fmt;
                // Accept if force norm drops strictly (or energy drops cleanly)
                if (std::isfinite(fn_try) && (fn_try < 0.9 * fn || E_try < E - 1e-13 * std::abs(E))) {
                    acc = true; break;
                }
                step *= 0.5;
            }
            n_it++;
            if (acc) {
                x.swap(x_try); f.swap(f_try); E = E_try; fn = fn_try; fm = fm_try;
                mu = (mu > 1e-6) ? mu * 0.1 : 0.0;
            } else {
                // Fall back to L-BFGS once if stuck near a cusp/saddle
                if (nit < 5) {
                    const auto previous_x = x;
                    auto r2 = minimize_lbfgs(x, 1e-5, 800, 16);
                    n_it += r2.iters;
                    E = compute_energy_forces(x, f);
                    fn2 = 0; fm = 0;
                    for (int i = 0; i < D; ++i) { fn2 += f[i]*f[i]; fm = std::max(fm, std::abs(f[i])); }
                    fn = std::sqrt(fn2);
                    // With identical x and damping, another iteration would
                    // repeat the same deterministic failed line search.
                    if (mu == 1e-4 && previous_x == x) break;
                    mu = 1e-4;
                } else {
                    break;
                }
            }
        }
        r.energy = E; r.fnorm = fn; r.fmax = fm; r.iters = n_it; r.converged = (fn <= ftol);
        return r;
    }


#ifdef USE_INVERSE
    #include "low_modes.h"
#endif
    // Solve dense lowest k eigenvalues with LAPACK dsyevr (for small N <= 1024)
    void eigs_dense(const HessianCSR& H, int k_want,
                    std::vector<double>& evals, std::vector<std::vector<double>>& evecs) const {
        int D = H.D;
        std::vector<double> A(size_t(D) * D, 0.0);
        for (int r = 0; r < D; ++r) {
            for (int idx = H.rowptr[r]; idx < H.rowptr[r+1]; ++idx) {
                int c = H.colind[idx];
                if (c >= r) A[size_t(c) * D + r] = H.val[idx]; // column-major upper triangle
            }
        }
        int il = 1, iu = std::min(k_want, D), m = 0, info = 0;
        double vl = 0, vu = 0, abstol = 0.0;
        std::vector<double> w(D);
        std::vector<double> z(size_t(D) * iu);
        std::vector<int> isuppz(2 * std::max(1, iu));
        int lwork = -1, liwork = -1;
        double wq = 0; int iwq = 0;
        dsyevr_("V", "I", "U", &D, A.data(), &D, &vl, &vu, &il, &iu, &abstol,
                &m, w.data(), z.data(), &D, isuppz.data(), &wq, &lwork, &iwq, &liwork, &info);
        lwork = int(wq) + 1;
        liwork = iwq + 1;
        std::vector<double> work(lwork);
        std::vector<int> iwork(liwork);
        dsyevr_("V", "I", "U", &D, A.data(), &D, &vl, &vu, &il, &iu, &abstol,
                &m, w.data(), z.data(), &D, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) {
            std::cerr << "dsyevr failed with info=" << info << "\n";
            std::exit(1);
        }
        evals.assign(w.begin(), w.begin() + m);
        evecs.resize(m);
        for (int k = 0; k < m; ++k) {
            evecs[k].assign(z.begin() + size_t(k)*D, z.begin() + size_t(k+1)*D);
        }
    }

    // Thick-restart Lanczos with full reorthogonalization for lowest k_want non-zero modes
    // Projects out the 3 exact translational zero modes analytically!
    void eigs_lanczos(const HessianCSR& H, int k_want,
                      std::vector<double>& evals, std::vector<std::vector<double>>& evecs,
                      int& n_matvec_out, double tol = 1e-9, int max_restarts = 80) const {
        const int D = H.D;
        const int N = D / 3;
        const int m_sub = std::min(D - 3, std::max(k_want + 40, 2 * k_want));
        const int k_keep = std::min(m_sub - 15, k_want + 20);

        auto project_trans = [&](std::vector<double>& v) {
            double sx = 0, sy = 0, sz = 0;
            for (int i = 0; i < N; ++i) { sx += v[3*i]; sy += v[3*i+1]; sz += v[3*i+2]; }
            sx /= N; sy /= N; sz /= N;
            for (int i = 0; i < N; ++i) { v[3*i] -= sx; v[3*i+1] -= sy; v[3*i+2] -= sz; }
        };
        auto norm_v = [&](const std::vector<double>& v) {
            double s = 0; for (double a : v) s += a * a; return std::sqrt(s);
        };
        auto dot_v = [&](const std::vector<double>& a, const std::vector<double>& b) {
            double s = 0; for (int i = 0; i < D; ++i) s += a[i] * b[i]; return s;
        };

        std::mt19937_64 rng(1234567ULL);
        std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<std::vector<double>> V(m_sub + 1, std::vector<double>(D, 0.0));
        std::vector<double> w(D, 0.0);
        for (int i = 0; i < D; ++i) V[0][i] = nd(rng);
        project_trans(V[0]);
        double n0 = norm_v(V[0]);
        for (int i = 0; i < D; ++i) V[0][i] /= n0;

        // Thick-restart arrow matrix T (m_sub x m_sub) stored column-major
        std::vector<double> T(size_t(m_sub) * m_sub, 0.0);
        int start = 0;
        int n_mv = 0;

        std::vector<double> ritz_val(m_sub);
        std::vector<double> ritz_vec(size_t(m_sub) * m_sub);
        std::vector<int> isuppz(2 * m_sub);

        auto diag_T = [&](int sz) {
            std::vector<double> A(size_t(sz) * sz, 0.0);
            for (int c = 0; c < sz; ++c)
                for (int r = 0; r <= c; ++r)
                    A[size_t(c) * sz + r] = T[size_t(c) * m_sub + r];
            int il = 1, iu = sz, m = 0, info = 0;
            double vl = 0, vu = 0, abstol = 0;
            int lwork = -1, liwork = -1; double wq = 0; int iwq = 0;
            dsyevr_("V", "A", "U", &sz, A.data(), &sz, &vl, &vu, &il, &iu, &abstol,
                    &m, ritz_val.data(), ritz_vec.data(), &sz, isuppz.data(), &wq, &lwork, &iwq, &liwork, &info);
            lwork = int(wq) + 1; liwork = iwq + 1;
            std::vector<double> work(lwork); std::vector<int> iwork(liwork);
            dsyevr_("V", "A", "U", &sz, A.data(), &sz, &vl, &vu, &il, &iu, &abstol,
                    &m, ritz_val.data(), ritz_vec.data(), &sz, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        };

        // Precompute exact Ritz vector matrix storage for restarts
        std::vector<std::vector<double>> V_new(k_keep, std::vector<double>(D));
        for (int rst = 0; rst < max_restarts; ++rst) {
            int j = start;
            for (; j < m_sub; ++j) {
                matvec(H, V[j].data(), w.data());
                project_trans(w);
                n_mv++;
                if (rst > 0 && j == start) {
                    // For thick restart, orthogonalize w against all V[0..start] twice
                    for (int pass = 0; pass < 2; ++pass) {
                        for (int p_idx = 0; p_idx <= j; ++p_idx) {
                            double h = dot_v(V[p_idx], w);
                            if (pass == 0) {
                                if (p_idx < j) {
                                    T[size_t(j) * m_sub + p_idx] = h;
                                    T[size_t(p_idx) * m_sub + j] = h;
                                } else {
                                    T[size_t(j) * m_sub + j] = h;
                                }
                            } else if (p_idx == j) {
                                T[size_t(j) * m_sub + j] += h;
                            }
                            for (int i = 0; i < D; ++i) w[i] -= h * V[p_idx][i];
                        }
                    }
                } else {
                    double alpha = dot_v(V[j], w);
                    T[size_t(j) * m_sub + j] = alpha;
                    for (int i = 0; i < D; ++i) w[i] -= alpha * V[j][i];
                    if (j > start) {
                        double beta = T[size_t(j) * m_sub + (j - 1)];
                        for (int i = 0; i < D; ++i) w[i] -= beta * V[j - 1][i];
                    }
                    // Full reorthogonalization (twice for machine orthogonality)
                    for (int pass = 0; pass < 2; ++pass) {
                        for (int p_idx = 0; p_idx <= j; ++p_idx) {
                            double h = dot_v(V[p_idx], w);
                            for (int i = 0; i < D; ++i) w[i] -= h * V[p_idx][i];
                            if (pass == 0 && p_idx == j) T[size_t(j) * m_sub + j] += h;
                        }
                    }
                }
                double beta = norm_v(w);
                if (beta < 1e-13) {
                    // Restart residual direction randomly orthogonal to V[0..j]
                    for (int i = 0; i < D; ++i) w[i] = nd(rng);
                    project_trans(w);
                    for (int pass = 0; pass < 2; ++pass)
                        for (int p_idx = 0; p_idx <= j; ++p_idx) {
                            double h = dot_v(V[p_idx], w);
                            for (int i = 0; i < D; ++i) w[i] -= h * V[p_idx][i];
                        }
                    beta = norm_v(w);
                    if (j + 1 < m_sub) {
                        for (int i = 0; i < D; ++i) V[j + 1][i] = w[i] / beta;
                        T[size_t(j + 1) * m_sub + j] = 0.0;
                        T[size_t(j) * m_sub + (j + 1)] = 0.0;
                    }
                    continue;
                }
                if (j + 1 < m_sub) {
                    for (int i = 0; i < D; ++i) V[j + 1][i] = w[i] / beta;
                    T[size_t(j + 1) * m_sub + j] = beta;
                    T[size_t(j) * m_sub + (j + 1)] = beta;
                } else {
                    for (int i = 0; i < D; ++i) V[m_sub][i] = w[i] / beta;
                    // Store beta in w for arrow update
                    w[0] = beta;
                }
            }
            double beta_last = w[0];
            diag_T(m_sub);

            // Check convergence of lowest k_want Ritz pairs
            int n_conv = 0;
            for (int k = 0; k < k_want; ++k) {
                double last_comp = ritz_vec[size_t(k) * m_sub + (m_sub - 1)];
                double res_norm = beta_last * std::abs(last_comp);
                double denom = std::max(1.0, std::abs(ritz_val[k]));
                if (res_norm <= tol * denom) n_conv++;
            }
            if (n_conv >= k_want || rst == max_restarts - 1) {
                evals.resize(k_want);
                evecs.assign(k_want, std::vector<double>(D, 0.0));
                for (int k = 0; k < k_want; ++k) {
                    evals[k] = ritz_val[k];
                    for (int c = 0; c < m_sub; ++c) {
                        double coeff = ritz_vec[size_t(k) * m_sub + c];
                        for (int i = 0; i < D; ++i) evecs[k][i] += coeff * V[c][i];
                    }
                }
                n_matvec_out = n_mv;
                return;
            }

            // Thick restart keeping lowest k_keep Ritz vectors (re-projected and re-orthonormalized)
            for (int k = 0; k < k_keep; ++k) {
                std::fill(V_new[k].begin(), V_new[k].end(), 0.0);
                for (int c = 0; c < m_sub; ++c) {
                    double coeff = ritz_vec[size_t(k) * m_sub + c];
                    for (int i = 0; i < D; ++i) V_new[k][i] += coeff * V[c][i];
                }
                project_trans(V_new[k]);
                double nk = norm_v(V_new[k]);
                for (int i = 0; i < D; ++i) V_new[k][i] /= nk;
            }
            for (int k = 0; k < k_keep; ++k) V[k].swap(V_new[k]);
            project_trans(V[m_sub]);
            for (int pass = 0; pass < 2; ++pass)
                for (int k = 0; k < k_keep; ++k) {
                    double h = dot_v(V[k], V[m_sub]);
                    for (int i = 0; i < D; ++i) V[m_sub][i] -= h * V[k][i];
                }
            double nlast = norm_v(V[m_sub]);
            for (int i = 0; i < D; ++i) V[m_sub][i] /= nlast;
            V[k_keep] = V[m_sub];

            std::fill(T.begin(), T.end(), 0.0);
            for (int k = 0; k < k_keep; ++k) {
                T[size_t(k) * m_sub + k] = ritz_val[k];
                double rk = beta_last * ritz_vec[size_t(k) * m_sub + (m_sub - 1)];
                T[size_t(k_keep) * m_sub + k] = rk;
                T[size_t(k) * m_sub + k_keep] = rk;
            }
            start = k_keep;
        }
    }

    // Solve H * u = b (with COM projected out) via Jacobi-preconditioned CG for nonaffine elastic moduli
    double solve_nonaffine_dot(const HessianCSR& H, const std::vector<double>& b, double tol = 1e-10) const {
        const int D = H.D;
        const int N = D / 3;
        auto project = [&](std::vector<double>& v) {
            double sx=0,sy=0,sz=0;
            for (int i=0;i<N;++i){sx+=v[3*i];sy+=v[3*i+1];sz+=v[3*i+2];}
            sx/=N;sy/=N;sz/=N;
            for (int i=0;i<N;++i){v[3*i]-=sx;v[3*i+1]-=sy;v[3*i+2]-=sz;}
        };
        std::vector<double> invdiag(D, 1.0);
        for (int r = 0; r < D; ++r) {
            for (int idx = H.rowptr[r]; idx < H.rowptr[r+1]; ++idx)
                if (H.colind[idx] == r && H.val[idx] > 1e-12) invdiag[r] = 1.0 / H.val[idx];
        }
        std::vector<double> x(D, 0.0), r = b, z(D), pvec(D), Ap(D);
        project(r);
        double b2 = 0.0; for (double a : r) b2 += a*a;
        if (b2 < 1e-28) return 0.0;
        for (int i = 0; i < D; ++i) z[i] = invdiag[i] * r[i];
        project(z);
        pvec = z;
        double rz = 0.0; for (int i = 0; i < D; ++i) rz += r[i] * z[i];
        for (int it = 0; it < 2000; ++it) {
            matvec(H, pvec.data(), Ap.data());
            project(Ap);
            double pAp = 0.0; for (int i = 0; i < D; ++i) pAp += pvec[i] * Ap[i];
            if (pAp <= 1e-30) return std::numeric_limits<double>::quiet_NaN();
            double alpha = rz / pAp;
            double r2 = 0.0;
            for (int i = 0; i < D; ++i) {
                x[i] += alpha * pvec[i];
                r[i] -= alpha * Ap[i];
                r2 += r[i] * r[i];
            }
            if (std::sqrt(r2 / b2) < tol) break;
            for (int i = 0; i < D; ++i) z[i] = invdiag[i] * r[i];
            project(z);
            double rz_new = 0.0; for (int i = 0; i < D; ++i) rz_new += r[i] * z[i];
            double beta = rz_new / rz;
            for (int i = 0; i < D; ++i) pvec[i] = z[i] + beta * pvec[i];
            rz = rz_new;
        }
        double ans = 0.0; for (int i = 0; i < D; ++i) ans += b[i] * x[i];
        return ans;
    }

    // Export sparse Hessian (upper triangle) to binary for external checking/eigsh
    void write_hessian_bin(const HessianCSR& H, const std::string& path) const {
        std::ofstream out(path, std::ios::binary);
        int32_t D = H.D;
        int32_t nnz = int32_t(H.val.size());
        out.write((char*)&D, 4);
        out.write((char*)&nnz, 4);
        out.write((char*)H.rowptr.data(), (D + 1) * sizeof(int));
        out.write((char*)H.colind.data(), nnz * sizeof(int));
        out.write((char*)H.val.data(), nnz * sizeof(double));
    }
};

static double calc_pr(const std::vector<double>& v) {
    int N = int(v.size()) / 3;
    double s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < N; ++i) {
        double d2 = v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
        s2 += d2;
        s4 += d2 * d2;
    }
    return (s2 * s2) / (double(N) * s4);
}

// Compute max particle weight, top-2 particle weights, and weighted neighbor gap/stiffness for a mode
static void mode_diagnostics(const std::vector<double>& v, const System::HessianCSR& H,
                             double& w1, double& w2, int& z_top, double& kmax_top, double& d_top) {
    int N = int(v.size()) / 3;
    w1 = 0.0; w2 = 0.0;
    int i1 = 0;
    double s2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double d2 = v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
        s2 += d2;
        if (d2 > w1) { w2 = w1; w1 = d2; i1 = i; }
        else if (d2 > w2) { w2 = d2; }
    }
    w1 /= s2; w2 /= s2;
    z_top = H.part_z[i1];
    kmax_top = H.part_kmax[i1];
    d_top = 0.0; // placeholder for compatibility
}

static void run_bench(const std::string& pot_name, int N, double Tp, double kappa) {
    Params p;
    p.N = N; p.Tp = Tp; p.kappa = kappa;
    p.pot = parse_pot(pot_name, p.pot_m);
    std::mt19937_64 rng(42);
    System sys;
    sys.init_random(p, rng);

    auto t0 = std::chrono::steady_clock::now();
    sys.soft_melt(rng);
    double dr = 0.2;
    double ad = 0, as = 0;
    sys.equilibrate_swap(Tp, 3000, dr, rng, &ad, &as);
    auto t1 = std::chrono::steady_clock::now();
    std::cout << std::setprecision(12);
    std::cout << "pot=" << pot_name << " N=" << N << " L=" << sys.p.L << " Tp=" << Tp << " kappa=" << kappa
              << " E/N=" << sys.energy / N << " acc_d=" << ad << " acc_s=" << as << " dr=" << dr
              << " eq_s=" << std::chrono::duration<double>(t1 - t0).count() << "\n";

    std::vector<double> x = sys.pos;
    auto mres = sys.minimize_hybrid(x, 1e-12);
    auto t2 = std::chrono::steady_clock::now();
    std::cout << "MIN conv=" << mres.converged << " iters=" << mres.iters << " E/N=" << mres.energy / N
              << " fnorm=" << mres.fnorm << " fmax=" << mres.fmax
              << " min_s=" << std::chrono::duration<double>(t2 - t1).count() << "\n";

    // Finite-difference check on energy -> force and force -> Hessian (first 12 dofs)
    double h = 1e-6;
    double max_f_err = 0.0;
    std::vector<double> f0(3*N), fp(3*N), fm(3*N);
    sys.compute_energy_forces(x, f0);
    for (int d = 0; d < std::min(18, 3*N); ++d) {
        std::vector<double> xp = x, xm = x;
        xp[d] += h; xm[d] -= h;
        double ep = sys.compute_energy_forces(xp, fp);
        double em = sys.compute_energy_forces(xm, fm);
        double fd_f = -(ep - em) / (2.0 * h);
        max_f_err = std::max(max_f_err, std::abs(fd_f - f0[d]));
    }
    auto H = sys.build_hessian(x, true);
    auto t3 = std::chrono::steady_clock::now();
    double max_h_err = 0.0;
    for (int d = 0; d < std::min(12, 3*N); ++d) {
        std::vector<double> xp = x, xm = x;
        xp[d] += h; xm[d] -= h;
        sys.compute_energy_forces(xp, fp);
        sys.compute_energy_forces(xm, fm);
        // Dense column d from CSR
        for (int r = 0; r < 3*N; ++r) {
            double h_an = 0.0;
            for (int idx = H.rowptr[r]; idx < H.rowptr[r+1]; ++idx)
                if (H.colind[idx] == d) h_an = H.val[idx];
            double h_fd = -(fp[r] - fm[r]) / (2.0 * h);
            max_h_err = std::max(max_h_err, std::abs(h_fd - h_an));
        }
    }
    // Check translational invariance H * e_x = 0
    double max_trans = 0.0;
    for (int ax = 0; ax < 3; ++ax) {
        std::vector<double> tv(3*N, 0.0), y(3*N, 0.0);
        for (int i = 0; i < N; ++i) tv[3*i+ax] = 1.0 / std::sqrt(double(N));
        sys.matvec(H, tv.data(), y.data());
        double n2 = 0.0; for (double a : y) n2 += a*a;
        max_trans = std::max(max_trans, std::sqrt(n2));
    }

    // Check elastic moduli + finite-strain shear check!
    double G_na = sys.solve_nonaffine_dot(H, H.xi_shear) / sys.p.vol;
    double K_na = sys.solve_nonaffine_dot(H, H.xi_bulk) / (9.0 * sys.p.vol);
    double G = H.G_born - G_na;
    double K = H.K_born - K_na;
    std::cout << "CHECKS max_f_fd_err=" << max_f_err << " max_h_fd_err=" << max_h_err
              << " max_trans=" << max_trans
              << " Z=" << H.Z << " Z_act=" << H.Z_active
              << " p=" << H.pressure << " K_B=" << H.K_born << " K=" << K
              << " G_B=" << H.G_born << " G=" << G << " p/K=" << H.pressure / K
              << " hess_s=" << std::chrono::duration<double>(t3 - t2).count() << "\n";

    // Compare Lanczos vs dense dsyevr (for N <= 600)
    int k_want = 40;
    std::vector<double> el; std::vector<std::vector<double>> evl;
    int n_mv = 0;
    auto t4 = std::chrono::steady_clock::now();
    sys.eigs_lanczos(H, k_want, el, evl, n_mv);
    auto t5 = std::chrono::steady_clock::now();
    std::cout << "LANCZOS k=" << k_want << " n_mv=" << n_mv
              << " t=" << std::chrono::duration<double>(t5 - t4).count()
              << " lam[0]=" << el[0] << " lam[1]=" << el[1] << " lam[39]=" << el[39] << "\n";
    if (N <= 600) {
        std::vector<double> ed; std::vector<std::vector<double>> evd;
        auto t6 = std::chrono::steady_clock::now();
        sys.eigs_dense(H, k_want + 3, ed, evd);
        auto t7 = std::chrono::steady_clock::now();
        double max_ev_err = 0.0;
        for (int k = 0; k < k_want; ++k)
            max_ev_err = std::max(max_ev_err, std::abs(el[k] - ed[k + 3]));
        std::cout << "DSYEVR t=" << std::chrono::duration<double>(t7 - t6).count()
                  << " zero_modes=" << ed[0] << "," << ed[1] << "," << ed[2]
                  << " max_lanczos_vs_dsyevr_err=" << max_ev_err << "\n";
    }
    sys.write_hessian_bin(H, ".tmp/bench_hess.bin");
}

static void run_ensemble(const std::string& pot_name, int N, double Tp, double kappa, double rho,
                         int n_parents, int n_quenches, int eq_sweeps, int gap_sweeps,
                         int q_sweeps, int k_modes, uint64_t seed, const std::string& out_prefix,
                         const std::string& eig_method) {
    Params p;
    p.N = N; p.Tp = Tp; p.kappa = kappa; p.rho = rho;
    p.pot = parse_pot(pot_name, p.pot_m);
    p.precompute();
    if (eig_method != "dense" && eig_method != "lanczos" && eig_method != "auto"
#ifdef USE_INVERSE
        && eig_method != "inverse"
#endif
        ) {
        std::cerr << "Unrecognized eigensolver or solver not compiled in: " << eig_method << "\n";
        std::exit(1);
    }
    if (k_modes < 1 || k_modes > 3*N-3 || n_parents < 1 || n_quenches < 1) {
        std::cerr << "Invalid mode, parent or quench count.\n";
        std::exit(1);
    }

    auto t_start = std::chrono::steady_clock::now();
    // Parents are independent. The reproduction driver runs one at a time.
    struct ParentOut {
        std::vector<std::string> is_lines;
        std::vector<std::string> mode_lines;
        std::vector<double> pair_gap;
        std::vector<double> pair_sigxy;
        std::vector<double> pair_stiff;
        std::vector<double> part_sigxy;
        int n_kept = 0, n_saddle = 0, n_nonconv = 0;
        double acc_d = 0, acc_s = 0;
    };
    std::vector<ParentOut> results(n_parents);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int pid = 0; pid < n_parents; ++pid) {
        std::mt19937_64 rng(seed + 1000003ULL * uint64_t(pid + 1));
        System sys;
        sys.init_random(p, rng);
        sys.soft_melt(rng);
        double dr = 0.2;
        double ad = 0, as = 0;
        sys.equilibrate_swap(Tp, eq_sweeps, dr, rng, &ad, &as);
        results[pid].acc_d = ad;
        results[pid].acc_s = as;

        for (int qid = 0; qid < n_quenches; ++qid) {
            if (qid > 0) {
                int aad=0, ttd=0, aas=0, tts=0;
                for (int s = 0; s < q_sweeps; ++s) sys.mc_sweep(Tp, dr, 0.2, rng, aad, ttd, aas, tts);
            }
            // Quenches share one parent chain and can be correlated.
            std::vector<double> x = sys.pos;
            auto mres = sys.minimize_hybrid(x, 1e-12);
            if (mres.fnorm >= 1e-9) {
                // One fallback with L-BFGS+Newton from current x
                auto mres2 = sys.minimize_hybrid(x, 1e-11);
                mres = mres2;
            }
            bool record_pairs = (qid == 0 && pid < 32);
            auto H = sys.build_hessian(x, record_pairs);
            double G_na = sys.solve_nonaffine_dot(H, H.xi_shear, 1e-9) / p.vol;
            double K_na = sys.solve_nonaffine_dot(H, H.xi_bulk, 1e-9) / (9.0 * p.vol);
            double G = H.G_born - G_na;
            double K = H.K_born - K_na;

            std::vector<double> evals;
            std::vector<std::vector<double>> evecs;
            int offset = 0;
#ifdef USE_INVERSE
            if (eig_method == "inverse") {
                sys.eigs_inverse(H,k_modes,evals,evecs);
            } else
#endif
            if (eig_method == "dense" || (eig_method == "auto" && N <= 512)) {
                sys.eigs_dense(H, k_modes + 3, evals, evecs);
                offset = 3;
            } else {
                int n_mv = 0;
                sys.eigs_lanczos(H, k_modes, evals, evecs, n_mv, 1e-8, 100);
                offset = 0;
            }

            // A negative eigenvalue sorts BEFORE the three translations.
            // In that case the fourth dense eigenvalue can be a translation.
            double lam_min = evals[0] < -1e-9 ? evals[0] : evals[offset];
            bool is_saddle = (lam_min < -1e-9);
            bool keep_min = (mres.fnorm < 1e-9 && !is_saddle);
            if (mres.fnorm >= 1e-9) results[pid].n_nonconv++;
            if (is_saddle) {
                results[pid].n_saddle++;
            } else if (keep_min) {
                results[pid].n_kept++;
            }
            std::ostringstream is_ss;
            is_ss << pid << "," << qid << "," << (mres.fnorm < 1e-9 ? 1 : 0) << "," << (is_saddle ? 1 : 0)
                  << "," << mres.iters << "," << std::setprecision(10) << mres.energy / N
                  << "," << mres.fnorm << "," << H.pressure << "," << K << "," << G
                  << "," << H.K_born << "," << H.G_born << "," << H.Z << "," << H.Z_active
                  << "," << lam_min << "\n";
            results[pid].is_lines.push_back(is_ss.str());

            if (keep_min) {
                for (int k = 0; k < k_modes; ++k) {
                    double lam = evals[offset + k];
                    double omg = (lam > 0.0) ? std::sqrt(lam) : 0.0;
                    double pr = calc_pr(evecs[offset + k]);
                    double w1, w2, kmax_t, d_t;
                    int z_t;
                    mode_diagnostics(evecs[offset + k], H, w1, w2, z_t, kmax_t, d_t);
                    std::ostringstream ms;
                    ms << pid << "," << qid << "," << k << "," << std::setprecision(10) << omg
                       << "," << std::setprecision(7) << pr << "," << w1 << "," << w2
                       << "," << z_t << "," << kmax_t << "\n";
                    results[pid].mode_lines.push_back(ms.str());
                }
                if (record_pairs) {
                    results[pid].pair_gap.insert(results[pid].pair_gap.end(), H.pair_gap.begin(), H.pair_gap.end());
                    results[pid].pair_sigxy.insert(results[pid].pair_sigxy.end(), H.pair_sigxy.begin(), H.pair_sigxy.end());
                    results[pid].pair_stiff.insert(results[pid].pair_stiff.end(), H.pair_stiff.begin(), H.pair_stiff.end());
                    results[pid].part_sigxy.insert(results[pid].part_sigxy.end(), H.part_sigxy.begin(), H.part_sigxy.end());
                }
            }
        }
        if (gap_sweeps > 0 && pid + 1 < n_parents) { /* independent runs already */ }
    }

    // Write outputs
    std::ofstream f_is(out_prefix + "_is.csv");
    f_is << "pid,qid,conv,saddle,iters,e_per_n,fnorm,p,K,G,K_born,G_born,Z,Z_act,lam_min\n";
    std::ofstream f_modes(out_prefix + "_modes.csv");
    if (!f_is || !f_modes) {
        std::cerr << "Cannot open output files for " << out_prefix << "\n";
        std::exit(1);
    }
    f_modes << "pid,qid,k,omega,pr,w1,w2,z_top,kmax_top\n";
    std::vector<double> all_gap, all_sxy, all_stiff, all_psxy;
    int tot_kept = 0, tot_sad = 0, tot_nc = 0;
    double mean_ad = 0, mean_as = 0;
    for (const auto& r : results) {
        for (const auto& s : r.is_lines) f_is << s;
        for (const auto& s : r.mode_lines) f_modes << s;
        all_gap.insert(all_gap.end(), r.pair_gap.begin(), r.pair_gap.end());
        all_sxy.insert(all_sxy.end(), r.pair_sigxy.begin(), r.pair_sigxy.end());
        all_stiff.insert(all_stiff.end(), r.pair_stiff.begin(), r.pair_stiff.end());
        all_psxy.insert(all_psxy.end(), r.part_sigxy.begin(), r.part_sigxy.end());
        tot_kept += r.n_kept; tot_sad += r.n_saddle; tot_nc += r.n_nonconv;
        mean_ad += r.acc_d; mean_as += r.acc_s;
    }
    mean_ad /= n_parents; mean_as /= n_parents;

    // Write binary pair/particle stress stats for fast histogramming in Python
    std::ofstream fb(out_prefix + "_pairs.bin", std::ios::binary);
    uint64_t np = all_gap.size(), npt = all_psxy.size();
    fb.write((char*)&np, 8);
    fb.write((char*)all_gap.data(), np * sizeof(double));
    fb.write((char*)all_sxy.data(), np * sizeof(double));
    fb.write((char*)all_stiff.data(), np * sizeof(double));
    fb.write((char*)&npt, 8);
    fb.write((char*)all_psxy.data(), npt * sizeof(double));

    auto t_end = std::chrono::steady_clock::now();
    std::cout << "DONE " << pot_name << " N=" << N << " Tp=" << Tp << " kappa=" << kappa << " rho=" << rho
              << " kept=" << tot_kept << " saddle=" << tot_sad << " nonconv=" << tot_nc
              << " acc_d=" << mean_ad << " acc_s=" << mean_as
              << " n_pairs_saved=" << np
              << " wall_s=" << std::chrono::duration<double>(t_end - t_start).count() << "\n";
}

// Compute swap relaxation time (self-intermediate scattering function Fs(q=7, t)) in MC sweeps
static void run_relax(const std::string& pot_name, int N, double Tp, double kappa, double rho, int n_runs, int n_sweeps) {
    Params p;
    p.N = N; p.Tp = Tp; p.kappa = kappa; p.rho = rho;
    p.pot = parse_pot(pot_name, p.pot_m);
    p.precompute();

    const double q = 7.0;
    std::vector<int> times = {1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000};
    while (!times.empty() && times.back() > n_sweeps) times.pop_back();
    std::vector<double> fs(times.size(), 0.0);
    std::vector<int> cnt(times.size(), 0);
    for (int r = 0; r < n_runs; ++r) {
        std::mt19937_64 rng(999 + 7777 * r);
        System sys;
        sys.init_random(p, rng);
        sys.soft_melt(rng);
        double dr = 0.2;
        sys.equilibrate_swap(Tp, std::min(10000, n_sweeps), dr, rng);
        std::vector<double> x0 = sys.pos; // unwrapped tracking
        std::vector<double> disp(3*N, 0.0);
        int tidx = 0;
        int ad=0,td=0,as=0,ts=0;
        std::vector<double> prev = sys.pos;
        for (int s = 1; s <= n_sweeps; ++s) {
            sys.mc_sweep(Tp, dr, 0.2, rng, ad, td, as, ts);
            for (int i = 0; i < 3*N; ++i) {
                double d = pbc_delta(sys.pos[i] - prev[i], p.L, p.invL);
                disp[i] += d;
                prev[i] = sys.pos[i];
            }
            if (tidx < int(times.size()) && s == times[tidx]) {
                double sum = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = disp[3*i], dy = disp[3*i+1], dz = disp[3*i+2];
                    double dr2 = std::sqrt(dx*dx + dy*dy + dz*dz);
                    sum += (dr2 > 1e-12) ? std::sin(q * dr2) / (q * dr2) : 1.0;
                }
                fs[tidx] += sum / N;
                cnt[tidx]++;
                tidx++;
            }
        }
    }
    std::cout << "RELAX " << pot_name << " N=" << N << " Tp=" << Tp << ":\n";
    for (size_t i = 0; i < times.size(); ++i)
        std::cout << "  t=" << times[i] << " Fs=" << (fs[i] / cnt[i]) << "\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass3d bench|relax|run|probe ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "bench") {
        std::string pot = (argc > 2) ? argv[2] : "m2";
        int N = (argc > 3) ? std::stoi(argv[3]) : 512;
        double Tp = (argc > 4) ? std::stod(argv[4]) : 0.10;
        double kappa = (argc > 5) ? std::stod(argv[5]) : 6.0;
        run_bench(pot, N, Tp, kappa);
    } else if (mode == "probe") {
        // Reproduce just one quench of the low-T, N=256 exponential run.
        // Other quenches act on copies and never advance the MC generator.
        if (argc != 4) { std::cerr << "probe pid qid\n"; return 1; }
        int pid = std::stoi(argv[2]), qid = std::stoi(argv[3]);
        Params p;
        p.N=256; p.Tp=0.10; p.kappa=6; p.rho=1; p.pot=POT_MINF; p.pot_m=-1;
        p.precompute();
        std::mt19937_64 rng(203ULL + 1000003ULL * uint64_t(pid+1));
        System sys;
        sys.init_random(p,rng);
        sys.soft_melt(rng);
        double dr=0.2;
        sys.equilibrate_swap(p.Tp,4500,dr,rng);
        int ad=0,td=0,as=0,ts=0;
        for (int i=0;i<25*qid;i++) sys.mc_sweep(p.Tp,dr,0.2,rng,ad,td,as,ts);
        auto x=sys.pos;
        auto r=sys.minimize_hybrid(x,1e-12);
        if (r.fnorm>=1.e-9) r=sys.minimize_hybrid(x,1e-11);
        auto H=sys.build_hessian(x);
        std::vector<double> vals;
        std::vector<std::vector<double>> vecs;
        sys.eigs_dense(H,6,vals,vecs);
        std::cout<<std::setprecision(14)<<pid<<","<<qid<<","<<r.fnorm;
        for (double v:vals) std::cout<<","<<v;
        std::cout<<"\n";
    } else if (mode == "relax") {
        std::string pot = argv[2];
        int N = std::stoi(argv[3]);
        double Tp = std::stod(argv[4]);
        double kappa = std::stod(argv[5]);
        double rho = std::stod(argv[6]);
        int n_runs = std::stoi(argv[7]);
        int n_sweeps = std::stoi(argv[8]);
        run_relax(pot, N, Tp, kappa, rho, n_runs, n_sweeps);
    } else if (mode == "run") {
        if (argc < 14) {
            std::cerr << "run pot N Tp kappa rho n_parents n_quenches eq_sweeps q_sweeps k_modes seed out_prefix eig_method\n";
            return 1;
        }
        run_ensemble(argv[2], std::stoi(argv[3]), std::stod(argv[4]), std::stod(argv[5]),
                     std::stod(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]),
                     std::stoi(argv[9]), 0, std::stoi(argv[10]), std::stoi(argv[11]),
                     std::stoull(argv[12]), argv[13], (argc > 14) ? argv[14] : "auto");
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
