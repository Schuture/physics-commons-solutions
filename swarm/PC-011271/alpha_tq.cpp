// alpha_tq.cpp — Dual-integrator (Guiding-Center RK4, Relativistic Full-Orbit Boris,
// Zero-Orbit-Width field-line streaming) 3.52 MeV fusion alpha disruption wall-heating
// simulator for ITER Q=10 Scenario #2 (and TFTR / Rechester-Rosenbluth benchmarks).
//
// Physics features:
//   - 2D C^2 natural tensor-product cubic B-spline Grad-Shafranov equilibrium
//     (exact analytic derivatives psi_R, psi_Z, psi_RR, psi_RZ, psi_ZZ; div B0 = 0).
//   - Strictly divergence-free 3D time-dependent stochastic perturbation via toroidal
//     vector potential delta A = (psi_tilde / R) e_phi, using singularity-free complex
//     harmonic polynomials (x_a + i z_a)^m (exact analytic 1st & 2nd derivatives; div dB = 0
//     to machine precision), auto-calibrated to true RMS sqrt(<dB_perp^2>)/B0.
//   - Exact Faraday 3D inductive electric field E_3D = -(1/R)(d psi_tilde/dt) e_phi
//     plus optional axisymmetric TQ/CQ inductive E_phi0(t).
//   - Bosch-Hale D-T reactivity & steady-state isotropic slowing-down alpha distribution
//     f0(r, v) matched to ITER Q=10 Scenario #2 (Lier et al. 2023 Table 1).
//   - Time-dependent NRL/Stix collisional electron+ion drag & pitch-angle deflection
//     through collapsing Te(r,t) and optional mitigated ne(t), with dynamic ln Lambda.
//   - Exact energy balance tracking (E_loss + E_coll + E_rem - E0 - E_E = 0) and
//     multi-resolution 2D wall/divertor fluence footprints [MJ/m^2].
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 alpha_tq.cpp -o alpha_tq
//
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Physical constants (SI)
static constexpr double PI   = 3.14159265358979323846;
static constexpr double TWOPI = 2.0 * PI;
static constexpr double MU0  = 4.0e-7 * PI;
static constexpr double EPS0 = 8.8541878128e-12;
static constexpr double QE   = 1.602176634e-19;
static constexpr double CLIGHT = 299792458.0;
static constexpr double C2   = CLIGHT * CLIGHT;
static constexpr double ME   = 9.1093837015e-31;
static constexpr double MD   = 2.01410177812 * 1.66053906660e-27;
static constexpr double MT   = 3.01604928199 * 1.66053906660e-27;
static constexpr double MA   = 4.001506179127 * 1.66053906660e-27;
static constexpr double MNE  = 20.1797 * 1.66053906660e-27;
static constexpr double HBAR = 1.054571817e-34;
static constexpr double E_ALPHA0 = 3.52e6 * QE;
static constexpr double V_ALPHA0 = 1.30293e7; // overwritten exactly at startup

// Fast deterministic PRNG (xoshiro256** per particle/thread)
struct RNG {
    uint64_t s[4];
    static inline uint64_t splitmix64(uint64_t &x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double gauss() {
        double u1 = std::max(1e-15, uni()), u2 = uni();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(TWOPI * u2);
    }
};

// ---------------------------------------------------------------------------
// 2D Natural Cubic B-Spline (C^2 exact derivatives)
// ---------------------------------------------------------------------------
struct BSpline2D {
    int nr = 0, nz = 0, stride = 0;
    double r0 = 0, r1 = 0, z0 = 0, z1 = 0;
    double dr = 1, dz = 1, idr = 1, idz = 1;
    // Ghost-padded coefficient array (nr+2) x (nz+2) -> zero branches in inner loop!
    std::vector<double> cp;

    static void solve_1d(const std::vector<double> &y, std::vector<double> &coef) {
        int n = (int)y.size();
        coef.assign(n, 0.0);
        std::vector<double> a(n, 1.0/6.0), b(n, 4.0/6.0), d(n, 1.0/6.0), rhs(y);
        a[0] = 0; b[0] = 1.0; d[0] = 0.0; rhs[0] = y[0];
        a[n-1] = 0; b[n-1] = 1.0; d[n-1] = 0.0; rhs[n-1] = y[n-1];
        for (int i = 1; i < n; ++i) {
            double w = a[i] / b[i-1];
            b[i] -= w * d[i-1];
            rhs[i] -= w * rhs[i-1];
        }
        coef[n-1] = rhs[n-1] / b[n-1];
        for (int i = n - 2; i >= 0; --i) {
            coef[i] = (rhs[i] - d[i] * coef[i+1]) / b[i];
        }
    }

    void build(int nr_, int nz_, double r0_, double r1_, double z0_, double z1_,
               const std::vector<double> &grid) {
        nr = nr_; nz = nz_; r0 = r0_; r1 = r1_; z0 = z0_; z1 = z1_;
        dr = (r1 - r0) / (nr - 1); dz = (z1 - z0) / (nz - 1);
        idr = 1.0 / dr; idz = 1.0 / dz;
        stride = nz + 2;
        std::vector<double> tmp(nr * nz), row(nr), solr(nr), col(nz), solz(nz);
        for (int j = 0; j < nz; ++j) {
            for (int i = 0; i < nr; ++i) row[i] = grid[i * nz + j];
            solve_1d(row, solr);
            for (int i = 0; i < nr; ++i) tmp[i * nz + j] = solr[i];
        }
        std::vector<double> c(nr * nz, 0.0);
        for (int i = 0; i < nr; ++i) {
            for (int j = 0; j < nz; ++j) col[j] = tmp[i * nz + j];
            solve_1d(col, solz);
            for (int j = 0; j < nz; ++j) c[i * nz + j] = solz[j];
        }
        cp.assign((nr + 2) * stride, 0.0);
        for (int i = 0; i < nr; ++i)
            for (int j = 0; j < nz; ++j)
                cp[(i + 1) * stride + (j + 1)] = c[i * nz + j];
        // Fill natural-BC ghost edges
        for (int i = 0; i < nr; ++i) {
            cp[(i + 1) * stride + 0]      = 2.0 * c[i * nz + 0]      - c[i * nz + 1];
            cp[(i + 1) * stride + nz + 1] = 2.0 * c[i * nz + nz - 1] - c[i * nz + nz - 2];
        }
        for (int j = 0; j < stride; ++j) {
            cp[0 * stride + j]          = 2.0 * cp[1 * stride + j]  - cp[2 * stride + j];
            cp[(nr + 1) * stride + j]   = 2.0 * cp[nr * stride + j] - cp[(nr - 1) * stride + j];
        }
    }

    static inline void b3_all(double t, double w[4], double dw[4], double ddw[4]) {
        double t2 = t*t, t3 = t2*t;
        double om = 1.0 - t, om2 = om*om;
        w[0] = (om2 * om) * (1.0/6.0);
        w[1] = (3.0*t3 - 6.0*t2 + 4.0) * (1.0/6.0);
        w[2] = (-3.0*t3 + 3.0*t2 + 3.0*t + 1.0) * (1.0/6.0);
        w[3] = t3 * (1.0/6.0);
        dw[0] = -0.5 * om2;
        dw[1] =  1.5*t2 - 2.0*t;
        dw[2] = -1.5*t2 + t + 0.5;
        dw[3] =  0.5 * t2;
        ddw[0] = om;
        ddw[1] = 3.0*t - 2.0;
        ddw[2] = -3.0*t + 1.0;
        ddw[3] = t;
    }

    inline void eval(double R, double Z, double &f, double &fR, double &fZ,
                     double &fRR, double &fRZ, double &fZZ) const {
        double u = (R - r0) * idr;
        double v = (Z - z0) * idz;
        int i = (int)u; if (u < 0.0) i = 0; else if (i > nr - 2) i = nr - 2;
        int j = (int)v; if (v < 0.0) j = 0; else if (j > nz - 2) j = nz - 2;
        double tr = u - i, tz = v - j;
        double wr[4], dwr[4], ddwr[4], wz[4], dwz[4], ddwz[4];
        b3_all(tr, wr, dwr, ddwr);
        b3_all(tz, wz, dwz, ddwz);
        f = fR = fZ = fRR = fRZ = fZZ = 0.0;
        const double *row = cp.data() + i * stride + j;
        for (int a = 0; a < 4; ++a) {
            const double *p = row + a * stride;
            double s0 = p[0]*wz[0]  + p[1]*wz[1]  + p[2]*wz[2]  + p[3]*wz[3];
            double s1 = p[0]*dwz[0] + p[1]*dwz[1] + p[2]*dwz[2] + p[3]*dwz[3];
            double s2 = p[0]*ddwz[0]+ p[1]*ddwz[1]+ p[2]*ddwz[2]+ p[3]*ddwz[3];
            f   += wr[a]   * s0;
            fR  += dwr[a]  * s0;
            fZ  += wr[a]   * s1;
            fRR += ddwr[a] * s0;
            fRZ += dwr[a]  * s1;
            fZZ += wr[a]   * s2;
        }
        fR  *= idr; fZ  *= idz;
        fRR *= idr * idr; fRZ *= idr * idz; fZZ *= idz * idz;
    }

    // Fast value + 1st-derivative-only evaluation (for Boris & ZOW!)
    inline void eval1(double R, double Z, double &f, double &fR, double &fZ) const {
        double u = (R - r0) * idr;
        double v = (Z - z0) * idz;
        int i = (int)u; if (u < 0.0) i = 0; else if (i > nr - 2) i = nr - 2;
        int j = (int)v; if (v < 0.0) j = 0; else if (j > nz - 2) j = nz - 2;
        double t = u - i, s = v - j;
        double t2=t*t, t3=t2*t, om=1.0-t, om2=om*om;
        double wr0=om2*om*(1.0/6.0), wr1=(3*t3-6*t2+4)*(1.0/6.0), wr2=(-3*t3+3*t2+3*t+1)*(1.0/6.0), wr3=t3*(1.0/6.0);
        double dwr0=-0.5*om2, dwr1=1.5*t2-2*t, dwr2=-1.5*t2+t+0.5, dwr3=0.5*t2;
        double s2=s*s, s3=s2*s, os=1.0-s, os2=os*os;
        double wz0=os2*os*(1.0/6.0), wz1=(3*s3-6*s2+4)*(1.0/6.0), wz2=(-3*s3+3*s2+3*s+1)*(1.0/6.0), wz3=s3*(1.0/6.0);
        double dwz0=-0.5*os2, dwz1=1.5*s2-2*s, dwz2=-1.5*s2+s+0.5, dwz3=0.5*s2;
        const double *p0 = cp.data() + i * stride + j;
        const double *p1 = p0 + stride, *p2 = p1 + stride, *p3 = p2 + stride;
        double a0 = p0[0]*wz0+p0[1]*wz1+p0[2]*wz2+p0[3]*wz3, b0 = p0[0]*dwz0+p0[1]*dwz1+p0[2]*dwz2+p0[3]*dwz3;
        double a1 = p1[0]*wz0+p1[1]*wz1+p1[2]*wz2+p1[3]*wz3, b1 = p1[0]*dwz0+p1[1]*dwz1+p1[2]*dwz2+p1[3]*dwz3;
        double a2 = p2[0]*wz0+p2[1]*wz1+p2[2]*wz2+p2[3]*wz3, b2 = p2[0]*dwz0+p2[1]*dwz1+p2[2]*dwz2+p2[3]*dwz3;
        double a3 = p3[0]*wz0+p3[1]*wz1+p3[2]*wz2+p3[3]*wz3, b3 = p3[0]*dwz0+p3[1]*dwz1+p3[2]*dwz2+p3[3]*dwz3;
        f  = wr0*a0 + wr1*a1 + wr2*a2 + wr3*a3;
        fR = (dwr0*a0 + dwr1*a1 + dwr2*a2 + dwr3*a3) * idr;
        fZ = (wr0*b0 + wr1*b1 + wr2*b2 + wr3*b3) * idz;
    }
};

// ---------------------------------------------------------------------------
// Equilibrium & Wall geometry (ITER GS spline, TFTR analytic, or RR slab)
// ---------------------------------------------------------------------------
struct WallSeg { double r0, z0, r1, z1, ds, nx, nz, area_full, s0; int tag; };

struct Equilibrium {
    std::string device = "iter"; // iter | tftr | rr_cyl
    BSpline2D spl;
    double psi_ax = -1.0, R_ax = 6.468, Z_ax = 0.0045;
    double R_X = 5.39, Z_X = -3.82;
    double F_edge2 = 1000.0, coeff_ff = 0.0, alpha_j = 0.80;
    double R_min_g = 3.7, R_max_g = 8.7, Z_min_g = -4.65, Z_max_g = 4.10;
    double R0 = 6.195, a_min = 2.023, B0 = 5.26;
    // Analytic TFTR / RR cylinder parameters
    double q0_c = 1.0, q1_c = 2.2; // q(r) = q0_c + q1_c * (r/a)^2
    double F_c = -12.6;
    // Safe inscribed rectangle inside wall polygon (skips intersection test!)
    double safe_r0 = 4.6, safe_r1 = 7.9, safe_z0 = -2.4, safe_z1 = 2.7;
    std::vector<WallSeg> wall;
    double total_wall_s = 0.0;
    double area_by_tag[4] = {0,0,0,0};

    // Kinetic pre-disruption profile params
    double ne0 = 1.0e20, ne_ped = 0.78e20, Te0_eV = 24700.0, Ti0_eV = 21200.0;
    double alpha_T = 1.22, f_DT = 0.85, Zeff_pre = 1.60;

    bool load_iter(const std::string &path) {
        device = "iter";
        std::ifstream f(path, std::ios::binary);
        if (!f) { std::cerr << "Cannot open " << path << "\n"; return false; }
        int nr = 0, nz = 0;
        f.read((char*)&nr, 4); f.read((char*)&nz, 4);
        double hdr1[7], hdr2[5];
        f.read((char*)hdr1, sizeof(hdr1));
        f.read((char*)hdr2, sizeof(hdr2));
        R_min_g = hdr1[0]; R_max_g = hdr1[1]; Z_min_g = hdr1[2]; Z_max_g = hdr1[3];
        psi_ax = hdr1[4]; R_ax = hdr1[5]; Z_ax = hdr1[6];
        R_X = hdr2[0]; Z_X = hdr2[1]; F_edge2 = hdr2[2]; coeff_ff = hdr2[3]; alpha_j = hdr2[4];
        std::vector<double> psi_grid(nr * nz);
        f.read((char*)psi_grid.data(), psi_grid.size() * sizeof(double));
        spl.build(nr, nz, R_min_g, R_max_g, Z_min_g, Z_max_g, psi_grid);
        build_F_table();
        // Verify spline reproduces grid points!
        double max_err = 0.0, dr = (R_max_g - R_min_g)/(nr-1), dz = (Z_max_g - Z_min_g)/(nz-1);
        for (int i = 0; i < nr; i += 4) for (int j = 0; j < nz; j += 4) {
            double v,a,b,c,d,e;
            spl.eval(R_min_g + i*dr, Z_min_g + j*dz, v,a,b,c,d,e);
            max_err = std::max(max_err, std::abs(v - psi_grid[i*nz + j]));
        }
        std::cout << "[EQ] ITER bicubic B-spline max node error: " << max_err
                  << " Wb/rad (psi_ax=" << psi_ax << ", ax=(" << R_ax << "," << Z_ax << "))\n";

        int nw = 0; f.read((char*)&nw, 4);
        std::vector<double> wr(nw), wz(nw); std::vector<int> wt(nw);
        for (int k = 0; k < nw; ++k) {
            f.read((char*)&wr[k], 8); f.read((char*)&wz[k], 8); f.read((char*)&wt[k], 4);
        }
        wall.clear(); total_wall_s = 0.0;
        for (int t = 0; t < 4; ++t) area_by_tag[t] = 0.0;
        for (int k = 0; k < nw; ++k) {
            int j = (k + 1) % nw;
            double dR = wr[j] - wr[k], dZ = wz[j] - wz[k];
            double ds = std::hypot(dR, dZ);
            // Outward normal for CCW polygon: (dZ, -dR)/ds
            double nx = dZ / ds, nz_ = -dR / ds;
            double rm = 0.5 * (wr[k] + wr[j]);
            double af = TWOPI * rm * ds;
            wall.push_back({wr[k], wz[k], wr[j], wz[j], ds, nx, nz_, af, total_wall_s, wt[k]});
            total_wall_s += ds;
            if (wt[k] >= 0 && wt[k] < 4) area_by_tag[wt[k]] += af;
        }
        // Verify orientation (outward normal should point away from axis on outer midplane)
        double test_dot = 0.0;
        for (const auto &seg : wall) {
            double rm = 0.5*(seg.r0+seg.r1), zm = 0.5*(seg.z0+seg.z1);
            test_dot += seg.nx*(rm - R_ax) + seg.nz*(zm - Z_ax);
        }
        if (test_dot < 0) for (auto &seg : wall) { seg.nx = -seg.nx; seg.nz = -seg.nz; }
        // Verify safe inscribed box lies strictly inside polygon
        safe_r0 = 4.60; safe_r1 = 7.90; safe_z0 = -2.20; safe_z1 = 2.60;
        R0 = 6.195; a_min = 2.023; B0 = 5.26;
        if (!is_inside(safe_r0, safe_z0) || !is_inside(safe_r1, safe_z0) ||
            !is_inside(safe_r0, safe_z1) || !is_inside(safe_r1, safe_z1)) {
            safe_r0 = 5.0; safe_r1 = 7.5; safe_z0 = -1.5; safe_z1 = 1.5;
        }
        return true;
    }

    void init_tftr() {
        device = "tftr";
        R0 = 2.52; a_min = 0.87; B0 = 5.0;
        R_ax = 2.52; Z_ax = 0.0; R_X = 2.52; Z_X = -1.2;
        q0_c = 1.0; q1_c = 2.5; // q(0)=1.0, q(a)=3.5
        F_c = -B0 * R0;
        psi_ax = -0.5 * B0 * a_min * a_min * (0.5 / q0_c); // exact check below
        // Circular limiter at a_wall = 0.90 m (Zweben NF 1999)
        double aw = 0.90;
        int nw = 96;
        wall.clear(); total_wall_s = 0.0;
        for (int t = 0; t < 4; ++t) area_by_tag[t] = 0.0;
        for (int k = 0; k < nw; ++k) {
            double t0 = TWOPI * k / nw, t1 = TWOPI * (k + 1) / nw;
            double r0 = R0 + aw*std::cos(t0), z0 = aw*std::sin(t0);
            double r1 = R0 + aw*std::cos(t1), z1 = aw*std::sin(t1);
            double ds = std::hypot(r1-r0, z1-z0);
            double rm = 0.5*(r0+r1);
            double nx = (rm - R0)/aw, nz_ = 0.5*(z0+z1)/aw;
            double af = TWOPI * rm * ds;
            int tag = (std::sin(0.5*(t0+t1)) > 0.65) ? 1 : ((std::cos(0.5*(t0+t1)) >= 0) ? 0 : 2);
            wall.push_back({r0, z0, r1, z1, ds, nx, nz_, af, total_wall_s, tag});
            total_wall_s += ds; area_by_tag[tag] += af;
        }
        safe_r0 = R0 - 0.55; safe_r1 = R0 + 0.55; safe_z0 = -0.55; safe_z1 = 0.55;
        ne0 = 6.0e19; ne_ped = 2.0e19; Te0_eV = 10000.0; Ti0_eV = 20000.0;
        alpha_T = 1.5; f_DT = 1.0; Zeff_pre = 2.0;
    }

    void init_rr_cyl() {
        device = "rr_cyl";
        R0 = 6.20; a_min = 2.00; B0 = 5.26;
        R_ax = 6.20; Z_ax = 0.0; R_X = 6.20; Z_X = -3.0;
        q0_c = 1.1; q1_c = 1.9; // q(0)=1.1, q(a)=3.0
        F_c = -B0 * R0;
        psi_ax = -(B0 * a_min * a_min / (2.0 * q1_c)) * std::log(1.0 + q1_c / q0_c);
        int nw = 96; double aw = 2.05;
        wall.clear(); total_wall_s = 0.0;
        for (int t = 0; t < 4; ++t) area_by_tag[t] = 0.0;
        for (int k = 0; k < nw; ++k) {
            double t0 = TWOPI * k / nw, t1 = TWOPI * (k + 1) / nw;
            double r0 = R0 + aw*std::cos(t0), z0 = aw*std::sin(t0);
            double r1 = R0 + aw*std::cos(t1), z1 = aw*std::sin(t1);
            double ds = std::hypot(r1-r0, z1-z0);
            double rm = 0.5*(r0+r1), af = TWOPI*rm*ds;
            wall.push_back({r0, z0, r1, z1, ds, (rm-R0)/aw, 0.5*(z0+z1)/aw, af, total_wall_s, 0});
            total_wall_s += ds; area_by_tag[0] += af;
        }
        safe_r0 = R0 - 1.3; safe_r1 = R0 + 1.3; safe_z0 = -1.3; safe_z1 = 1.3;
    }

    inline bool is_inside(double R, double Z) const {
        if (R > safe_r0 && R < safe_r1 && Z > safe_z0 && Z < safe_z1) return true;
        bool inside = false;
        for (const auto &s : wall) {
            if (((s.z0 > Z) != (s.z1 > Z)) &&
                (R < (s.r1 - s.r0) * (Z - s.z0) / (s.z1 - s.z0) + s.r0))
                inside = !inside;
        }
        return inside;
    }

    // Exact segment intersection: returns true if (r0,z0)->(r1,z1) crosses wall
    inline bool hit_wall(double r0, double z0, double r1, double z1,
                         double &frac, int &seg_idx, double &rh, double &zh) const {
        if (r1 > safe_r0 && r1 < safe_r1 && z1 > safe_z0 && z1 < safe_z1 &&
            r0 > safe_r0 && r0 < safe_r1 && z0 > safe_z0 && z0 < safe_z1) return false;
        double dr = r1 - r0, dz = z1 - z0;
        double best = 2.0; int bidx = -1;
        for (int i = 0; i < (int)wall.size(); ++i) {
            const auto &s = wall[i];
            double sr = s.r1 - s.r0, sz = s.z1 - s.z0;
            double det = dr * sz - dz * sr;
            if (std::abs(det) < 1e-18) continue;
            double q0 = s.r0 - r0, q1 = s.z0 - z0;
            double t = (q0 * sz - q1 * sr) / det;
            double u = (q0 * dz - q1 * dr) / det;
            if (t >= 0.0 && t <= 1.0 && u >= 0.0 && u <= 1.0 && t < best) {
                best = t; bidx = i;
            }
        }
        if (bidx >= 0) {
            frac = best; seg_idx = bidx;
            rh = r0 + best * dr; zh = z0 + best * dz;
            return true;
        }
        if (!is_inside(r1, z1)) {
            // fallback nearest segment
            double bd = 1e30; int bi = 0;
            for (int i = 0; i < (int)wall.size(); ++i) {
                const auto &s = wall[i];
                double d = std::hypot(r1 - 0.5*(s.r0+s.r1), z1 - 0.5*(s.z0+s.z1));
                if (d < bd) { bd = d; bi = i; }
            }
            frac = 1.0; seg_idx = bi; rh = r1; zh = z1;
            return true;
        }
        return false;
    }

    // Precomputed 1D lookup tables for F(u) and dF_dpsi(u) (eliminates pow() in hot loop!)
    static constexpr int NF_TAB = 1024;
    double F_tab[NF_TAB + 1];
    double dF_tab[NF_TAB + 1];
    double F_edge_val = -34.0;
    double idpsi_tot = 1.0;

    void build_F_table() {
        double dpsi_tot = std::abs(psi_ax);
        idpsi_tot = 1.0 / dpsi_tot;
        F_edge_val = -std::sqrt(std::max(1.0, F_edge2));
        for (int k = 0; k <= NF_TAB; ++k) {
            double u = (double)k / NF_TAB;
            double intf = 0.90 * std::pow(u, alpha_j + 1.0) / (alpha_j + 1.0)
                        + 0.10 * std::pow(u, 1.35) / 1.35;
            double F2 = std::max(1.0, F_edge2 + 2.0 * coeff_ff * intf);
            F_tab[k] = -std::sqrt(F2);
            double df_du = 0.90 * std::pow(u, alpha_j) + 0.10 * std::pow(u, 0.35);
            dF_tab[k] = (-coeff_ff * df_du * idpsi_tot) / F_tab[k];
        }
    }

    // Evaluate axisymmetric psi, derivatives, and F(psi), F'(psi)
    inline void eval_psi_F(double R, double Z, double &psi, double &pR, double &pZ,
                           double &pRR, double &pRZ, double &pZZ,
                           double &F, double &dF_dpsi) const {
        if (device == "iter") {
            double Rc = std::clamp(R, R_min_g + 1e-4, R_max_g - 1e-4);
            double Zc = std::clamp(Z, Z_min_g + 1e-4, Z_max_g - 1e-4);
            spl.eval(Rc, Zc, psi, pR, pZ, pRR, pRZ, pZZ);
            if (psi < 0.0 && Z > Z_X) {
                double u = std::min(1.0, -psi * idpsi_tot);
                double fu = u * NF_TAB;
                int k = std::min(NF_TAB - 1, (int)fu);
                double fr = fu - k;
                F = F_tab[k] + fr * (F_tab[k+1] - F_tab[k]);
                dF_dpsi = dF_tab[k] + fr * (dF_tab[k+1] - dF_tab[k]);
            } else {
                F = F_edge_val;
                dF_dpsi = 0.0;
            }
        } else {
            // Analytic circular tokamak with q(r) = q0_c + q1_c*(r/a)^2
            // dpsi/dr = (B0 * r) / q(r)  =>  psi = int_a^r B0 r' / (q0 + q1 (r'/a)^2) dr'
            // Wait: sign psi < 0 inside, psi = 0 at r = a!
            double dx = R - R0, dz = Z;
            double r2 = dx*dx + dz*dz;
            double a2 = a_min * a_min;
            double c0 = q0_c, c1 = q1_c;
            double g = c0 + c1 * r2 / a2;
            double ga = c0 + c1;
            double pref = B0 * a2 / (2.0 * c1);
            psi = pref * std::log(g / ga);
            double dpsi_dr2 = pref * (c1 / a2) / g; // = B0 / (2*g)
            double d2psi_d_r2 = -pref * (c1 / a2) * (c1 / a2) / (g * g);
            pR = 2.0 * dx * dpsi_dr2;
            pZ = 2.0 * dz * dpsi_dr2;
            pRR = 2.0 * dpsi_dr2 + 4.0 * dx * dx * d2psi_d_r2;
            pZZ = 2.0 * dpsi_dr2 + 4.0 * dz * dz * d2psi_d_r2;
            pRZ = 4.0 * dx * dz * d2psi_d_r2;
            F = F_c;
            dF_dpsi = 0.0;
        }
    }

    // Fast 1st-derivative-only evaluation (for ZOW, Boris, rho_pol)
    inline void eval_psi_F1(double R, double Z, double &psi, double &pR, double &pZ,
                            double &F) const {
        if (device == "iter") {
            double Rc = std::clamp(R, R_min_g + 1e-4, R_max_g - 1e-4);
            double Zc = std::clamp(Z, Z_min_g + 1e-4, Z_max_g - 1e-4);
            spl.eval1(Rc, Zc, psi, pR, pZ);
            if (psi < 0.0 && Z > Z_X) {
                double u = std::min(1.0, -psi * idpsi_tot);
                double fu = u * NF_TAB;
                int k = std::min(NF_TAB - 1, (int)fu);
                double fr = fu - k;
                F = F_tab[k] + fr * (F_tab[k+1] - F_tab[k]);
            } else {
                F = F_edge_val;
            }
        } else {
            double dx = R - R0, dz = Z;
            double r2 = dx*dx + dz*dz;
            double a2 = a_min * a_min;
            double c0 = q0_c, c1 = q1_c;
            double g = c0 + c1 * r2 / a2;
            double ga = c0 + c1;
            double pref = B0 * a2 / (2.0 * c1);
            psi = pref * std::log(g / ga);
            double dpsi_dr2 = pref * (c1 / a2) / g;
            pR = 2.0 * dx * dpsi_dr2;
            pZ = 2.0 * dz * dpsi_dr2;
            F = F_c;
        }
    }

    inline double psi_to_s_pol(double psi, double R, double Z) const {
        if (device == "iter") {
            if (psi >= 0.0 || Z < Z_X) {
                double r = 1.0 + std::sqrt(std::max(0.0, psi * idpsi_tot));
                return r * r;
            }
            return std::clamp(1.0 - psi / psi_ax, 0.0, 1.0);
        } else {
            double dx = R - R0, dz = Z;
            return (dx*dx + dz*dz) / (a_min * a_min);
        }
    }

    inline double rho_pol(double R, double Z) const {
        double psi, pR, pZ, F;
        eval_psi_F1(R, Z, psi, pR, pZ, F);
        if (device == "iter") {
            if (psi >= 0.0 || Z < Z_X) return 1.0 + std::sqrt(std::max(0.0, psi / std::abs(psi_ax)));
            return std::sqrt(std::clamp(1.0 - psi / psi_ax, 0.0, 1.0));
        } else {
            return std::hypot(R - R0, Z) / a_min;
        }
    }

    inline double ne_profile(double s_pol) const {
        if (s_pol >= 1.0) return 0.1 * ne_ped;
        double u = 1.0 - s_pol;
        return ne_ped + (ne0 - ne_ped) * std::pow(u, 0.35);
    }
    inline double Te_profile_eV(double s_pol) const {
        if (s_pol >= 1.0) return 200.0;
        double u = 1.0 - s_pol;
        return 500.0 + (Te0_eV - 500.0) * std::pow(u, alpha_T);
    }
    inline double Ti_profile_eV(double s_pol) const {
        if (s_pol >= 1.0) return 200.0;
        double u = 1.0 - s_pol;
        return 500.0 + (Ti0_eV - 500.0) * std::pow(u, alpha_T);
    }
};

// ---------------------------------------------------------------------------
// 3D Divergence-Free Perturbation Spectrum via precomputed 2D toroidal-harmonic
// C^2 cubic B-splines C_n(R,Z), S_n(R,Z):
//   psi_tilde(R, phi, Z, t) = g(t) sum_{n=1}^{Ntor} [C_n(R,Z) cos(n phi + om_n t)
//                                                  + S_n(R,Z) sin(n phi + om_n t)]
//   dB_R = -(1/R) d(psi_tilde)/dZ,  dB_Z = +(1/R) d(psi_tilde)/dR,  dB_phi = 0
// -> Strictly div(dB) = 0 to machine precision, O(1) uniform poloidal amplitude,
//    normalized by true RMS radial field sqrt(<(dB . e_rho / B0)^2>), and ~15x faster!
// ---------------------------------------------------------------------------
struct MHDMode {
    int m, n;
    double s0, sigma_s, amp, phase, omega, norm_w;
};

struct Field3D {
    const Equilibrium *eq = nullptr;
    std::string topo = "global";
    std::vector<MHDMode> modes;
    std::vector<int> active_n;
    std::vector<BSpline2D> spl_C, spl_S; // indexed matching active_n
    // Packed interleaved coefficients across all active_n for fast fused evaluation
    int nrg_p = 0, nzg_p = 0, stride_p = 0, n_cs = 0;
    double idr_p = 1.0, idz_p = 1.0;
    std::vector<double> cp_cs;
    double global_amp = 0.0;
    double dB_target = 0.0;
    double dB_actual = 0.0;
    double t_TQ = 1.5e-3;
    bool const_B = false;
    bool use_E3d = true;
    double E_phi0_max = 0.0;
    double f_rot_Hz = 0.0;
    double barrier_rho = 0.85;
    double barrier_atten = 0.15;
    bool use_barrier = false;
    bool use_core_cut = false;
    double core_cut_s = 0.42;
    double core_cut_w = 0.10;
    uint64_t phase_seed = 42;
    double R_min_p = 3.7, R_max_p = 8.7, Z_min_p = -4.65, Z_max_p = 4.10;

    static double q_approx(const Equilibrium &eq, double s) {
        if (eq.device != "iter") return eq.q0_c + eq.q1_c * s;
        return 1.030 + 0.50*s + 0.72*s*s + 1.15*std::pow(std::max(0.0, s), 5.0);
    }

    double find_s_for_q(double q_target) const {
        double lo = 0.01, hi = 0.99;
        for (int it = 0; it < 40; ++it) {
            double mid = 0.5*(lo + hi);
            if (q_approx(*eq, mid) < q_target) lo = mid; else hi = mid;
        }
        return 0.5*(lo + hi);
    }

    inline double radial_cut_val(double s) const {
        if (use_core_cut) return 0.5 * (1.0 - std::tanh((s - core_cut_s) / core_cut_w));
        if (use_barrier) {
            double s_b = barrier_rho * barrier_rho;
            return barrier_atten + (1.0 - barrier_atten) * 0.5 * (1.0 - std::tanh((s - s_b) / 0.035));
        }
        return 1.0;
    }

    void build(const Equilibrium &eq_, const std::string &topo_, double dB_rms,
               double t_TQ_, bool const_B_, bool use_E3d_, double E_phi0_max_,
               double f_rot_, uint64_t seed) {
        eq = &eq_; topo = topo_; dB_target = dB_rms; t_TQ = t_TQ_;
        const_B = const_B_; use_E3d = use_E3d_; E_phi0_max = E_phi0_max_;
        f_rot_Hz = f_rot_; phase_seed = seed;
        use_barrier = false; use_core_cut = false;
        modes.clear(); active_n.clear(); spl_C.clear(); spl_S.clear();
        if (topo == "axisym" || dB_rms <= 0.0) { global_amp = 0.0; dB_actual = 0.0; return; }

        RNG rng(seed);
        // Scale mode potential by 1/m so each resonant mode yields O(1) radial dB_r!
        auto add_mode = [&](int m, int n, double amp, double sig_rho = 0.14) {
            double qres = (double)m / (double)n;
            double s0 = (qres <= q_approx(*eq, 0.01)) ? 0.08 :
                        (qres >= q_approx(*eq, 0.99)) ? 0.96 : find_s_for_q(qres);
            double r_res = std::max(0.25, std::sqrt(s0));
            double sig_s = std::max(0.09, 2.0 * r_res * sig_rho);
            double ph = TWOPI * rng.uni();
            double om = n * TWOPI * f_rot_Hz;
            // For uniform radial dB_r across radius, weight psi_mn by 1/m (since dB_r ~ m * psi_mn / r)
            // and gently boost inner modes since r_res is smaller (r_res / m)
            double norm_w = r_res / std::max(1.0, (double)m);
            modes.push_back({m, n, s0, sig_s, amp, ph, om, norm_w});
        };

        if (topo == "core") {
            use_core_cut = true; core_cut_s = 0.42; core_cut_w = 0.08;
            add_mode(1, 1, 1.0, 0.22);
            add_mode(6, 5, 0.8, 0.16);
            add_mode(5, 4, 0.8, 0.16);
            add_mode(4, 3, 0.7, 0.16);
            add_mode(7, 5, 0.5, 0.14);
        } else if (topo == "global_n1") {
            add_mode(1, 1, 0.9, 0.28);
            add_mode(2, 1, 1.1, 0.30);
            add_mode(3, 1, 0.9, 0.24);
        } else if (topo == "lown") {
            add_mode(1, 1, 1.2, 0.26);
            add_mode(2, 1, 1.5, 0.26);
            add_mode(3, 2, 1.2, 0.22);
            add_mode(4, 3, 0.55, 0.16);
            add_mode(5, 3, 0.55, 0.16);
            add_mode(5, 2, 0.65, 0.17);
            add_mode(3, 1, 0.75, 0.18);
            add_mode(7, 3, 0.45, 0.16);
            add_mode(8, 3, 0.45, 0.16);
        } else if (topo == "global_narrow") {
            const int mn[][2] = {{1,1},{5,4},{4,3},{3,2},{5,3},{2,1},{7,3},{5,2},{8,3},{3,1}};
            for (auto &p : mn) add_mode(p[0], p[1], 1.0, 0.18);
        } else if (topo == "global_wide") {
            for (int n = 1; n <= 6; ++n)
                for (int m = n; m <= 3*n + 1; ++m) {
                    if (n > 1 && std::gcd(m, n) > 1) continue;
                    double qres = (double)m / n;
                    if (qres >= 1.0 && qres <= 3.35) add_mode(m, n, 1.0 / std::sqrt((double)n), 0.16);
                }
        } else {
            if (topo == "barrier") { use_barrier = true; barrier_rho = 0.85; barrier_atten = 0.15; }
            for (int n = 1; n <= 5; ++n)
                for (int m = n; m <= 3*n + 1; ++m) {
                    if (n > 1 && std::gcd(m, n) > 1) continue;
                    double qres = (double)m / n;
                    if (qres >= 1.0 && qres <= 3.35) add_mode(m, n, 1.0 / std::sqrt((double)n), 0.17);
                }
        }

        // Collect unique toroidal harmonics n
        for (const auto &md : modes)
            if (std::find(active_n.begin(), active_n.end(), md.n) == active_n.end())
                active_n.push_back(md.n);
        std::sort(active_n.begin(), active_n.end());

        // Precompute static 2D spline potentials C_n(R,Z), S_n(R,Z) on grid
        // Note: cos(m*th - n*phi + ph) = cos(m*th + ph) cos(n*phi) + sin(m*th + ph) sin(n*phi)
        // With rotation -om*t = -n*W*t, replace n*phi -> n*phi + om_n*t!
        int nrg = (eq->device == "iter") ? 129 : 97;
        int nzg = (eq->device == "iter") ? 161 : 97;
        if (eq->device == "iter") {
            R_min_p = eq->R_min_g; R_max_p = eq->R_max_g;
            Z_min_p = eq->Z_min_g; Z_max_p = eq->Z_max_g;
        } else {
            double pad = 1.18 * eq->a_min;
            R_min_p = eq->R0 - pad; R_max_p = eq->R0 + pad;
            Z_min_p = -pad; Z_max_p = pad;
        }
        double dr = (R_max_p - R_min_p) / (nrg - 1);
        double dz = (Z_max_p - Z_min_p) / (nzg - 1);
        double kappa_ell = (eq->device == "iter") ? 1.69 : 1.0;

        int Nn = (int)active_n.size();
        std::vector<std::vector<double>> Cg(Nn, std::vector<double>(nrg * nzg, 0.0));
        std::vector<std::vector<double>> Sg(Nn, std::vector<double>(nrg * nzg, 0.0));

        for (int i = 0; i < nrg; ++i) {
            double R = R_min_p + i * dr;
            for (int j = 0; j < nzg; ++j) {
                double Z = Z_min_p + j * dz;
                double psi, pR, pZ, pRR, pRZ, pZZ, F, dF;
                eq->eval_psi_F(R, Z, psi, pR, pZ, pRR, pRZ, pZZ, F, dF);
                double s;
                if (eq->device == "iter") {
                    s = (psi < 0.0) ? std::min(1.35, 1.0 - psi / eq->psi_ax) : std::min(1.35, 1.0 + psi / std::abs(eq->psi_ax));
                } else {
                    s = std::min(1.4, (std::hypot(R - eq->R0, Z) / eq->a_min) * (std::hypot(R - eq->R0, Z) / eq->a_min));
                }
                double hc = radial_cut_val(s);
                double xa = (R - eq->R_ax) / eq->a_min;
                double za = (Z - eq->Z_ax) / (kappa_ell * eq->a_min);
                double r_ell = std::hypot(xa, za);
                double th = std::atan2(za, xa);
                // Smooth regularity at axis (for m>=1, taper as r_ell^2/(r_ell^2 + 0.04) -> C^inf!)
                double ax_tap = (r_ell * r_ell) / (r_ell * r_ell + 0.03);
                // Smooth decay outside vessel gap s > 1.05
                double out_tap = (s > 1.05) ? std::exp(-((s - 1.05) * (s - 1.05)) / 0.06) : 1.0;
                int k = i * nzg + j;
                for (const auto &md : modes) {
                    int idx_n = (int)(std::lower_bound(active_n.begin(), active_n.end(), md.n) - active_n.begin());
                    double ds = s - md.s0;
                    double env = md.amp * md.norm_w * hc * ax_tap * out_tap *
                                 std::exp(-0.5 * ds * ds / (md.sigma_s * md.sigma_s));
                    // For m=1, multiply by r_ell^0.5/r_ell? ax_tap already makes m*th smooth at r=0!
                    // Keep m-harmonic phase strictly regular near axis: taper higher m slightly harder
                    double m_tap = (md.m > 3) ? std::pow(r_ell / std::sqrt(r_ell*r_ell + 0.04), std::min(md.m - 2, 4)) : 1.0;
                    // CRITICAL HELICITY SIGN:
                    // With B_phi < 0 and B_Z(outer midplane) > 0, field lines have d(theta)/d(phi) = -1/q!
                    // So resonant modes at q = m/n MUST be cos(m*th + n*phi + phase)
                    //   = cos(m*th + phase)*cos(n*phi) - sin(m*th + phase)*sin(n*phi)!
                    double ang_m = md.m * th + md.phase;
                    Cg[idx_n][k] += env * m_tap * std::cos(ang_m);
                    Sg[idx_n][k] -= env * m_tap * std::sin(ang_m);
                }
            }
        }
        spl_C.resize(Nn); spl_S.resize(Nn);
        for (int idx_n = 0; idx_n < Nn; ++idx_n) {
            spl_C[idx_n].build(nrg, nzg, R_min_p, R_max_p, Z_min_p, Z_max_p, Cg[idx_n]);
            spl_S[idx_n].build(nrg, nzg, R_min_p, R_max_p, Z_min_p, Z_max_p, Sg[idx_n]);
        }
        // Pack interleaved (C_0, S_0, C_1, S_1, ...) per padded grid node for fused spline eval
        nrg_p = nrg; nzg_p = nzg; stride_p = nzg + 2; n_cs = 2 * Nn;
        idr_p = 1.0 / dr; idz_p = 1.0 / dz;
        cp_cs.assign((nrg + 2) * stride_p * n_cs, 0.0);
        for (int i = 0; i < nrg + 2; ++i) {
            for (int j = 0; j < nzg + 2; ++j) {
                double *dst = cp_cs.data() + (i * stride_p + j) * n_cs;
                int src_idx = i * stride_p + j;
                for (int idx_n = 0; idx_n < Nn; ++idx_n) {
                    dst[2 * idx_n]     = spl_C[idx_n].cp[src_idx];
                    dst[2 * idx_n + 1] = spl_S[idx_n].cp[src_idx];
                }
            }
        }

        // Auto-calibrate global_amp by TRUE RMS radial field dB_r / B0 at plateau t = 0.5*t_TQ!
        global_amp = 1.0;
        double sum2 = 0.0; int cnt = 0;
        double rmin = 0.18, rmax = (topo == "core") ? 0.60 : 0.96;
        for (int ip = 0; ip < 16; ++ip) {
            double phi = TWOPI * ip / 16.0;
            for (int ir = 0; ir < 12; ++ir) {
                double rho_t = rmin + (rmax - rmin) * (ir + 0.5) / 12.0;
                for (int it = 0; it < 20; ++it) {
                    double th = TWOPI * it / 20.0;
                    double R = eq->R_ax + 0.85 * eq->a_min * rho_t * std::cos(th);
                    double Z = eq->Z_ax + 0.85 * kappa_ell * eq->a_min * rho_t * std::sin(th);
                    if (!eq->is_inside(R, Z)) continue;
                    double psi, pR, pZ, pRR, pRZ, pZZ, F, dF;
                    eq->eval_psi_F(R, Z, psi, pR, pZ, pRR, pRZ, pZZ, F, dF);
                    double gp = std::hypot(pR, pZ);
                    if (gp < 1e-8) continue;
                    double rho = eq->rho_pol(R, Z);
                    if (rho < rmin || rho > rmax) continue;
                    double dBR, dBZ;
                    eval_dB_raw(R, phi, Z, 0.5 * t_TQ, dBR, dBZ);
                    double dBr = (dBR * pR + dBZ * pZ) / gp;
                    sum2 += dBr * dBr;
                    ++cnt;
                }
            }
        }
        double rms1 = std::sqrt(sum2 / std::max(1, cnt));
        global_amp = (rms1 > 1e-30) ? (dB_target * eq->B0 / rms1) : 0.0;
        dB_actual = dB_target;
    }

    inline double time_env(double t, double &dg_dt) const {
        if (const_B) { dg_dt = 0.0; return 1.0; }
        double trise = 0.2 * t_TQ;
        if (t <= trise) {
            double ang = 0.5 * PI * std::max(0.0, t) / trise;
            dg_dt = (0.5 * PI / trise) * std::cos(ang);
            return std::sin(ang);
        } else if (t <= t_TQ) {
            dg_dt = 0.0; return 1.0;
        } else {
            double g = std::exp(-(t - t_TQ) / t_TQ);
            dg_dt = -g / t_TQ;
            return g;
        }
    }

    void eval_dB_raw(double R, double phi, double Z, double t, double &dBR, double &dBZ) const {
        double pt, ptR, ptZ, ptPhi, ptRR, ptRZ, ptZZ, ptRPhi, ptZPhi, pt_t;
        eval_psi_tilde(R, phi, Z, t, pt, ptR, ptZ, ptPhi, ptRR, ptRZ, ptZZ, ptRPhi, ptZPhi, pt_t, false);
        dBR = -ptZ / R;
        dBZ =  ptR / R;
    }

    inline void eval_psi_tilde(double R, double phi, double Z, double t,
                               double &pt, double &ptR, double &ptZ, double &ptPhi,
                               double &ptRR, double &ptRZ, double &ptZZ,
                               double &ptRPhi, double &ptZPhi, double &pt_t,
                               bool need_2nd) const {
        pt = ptR = ptZ = ptPhi = ptRR = ptRZ = ptZZ = ptRPhi = ptZPhi = pt_t = 0.0;
        if (global_amp == 0.0 || active_n.empty()) return;
        double dg_dt;
        double g = time_env(t, dg_dt);
        if (g == 0.0 && dg_dt == 0.0) return;

        double Rc = std::clamp(R, R_min_p + 1e-4, R_max_p - 1e-4);
        double Zc = std::clamp(Z, Z_min_p + 1e-4, Z_max_p - 1e-4);
        double pref = global_amp * g;
        double pref_t = global_amp * dg_dt;
        double om1 = TWOPI * f_rot_Hz;
        double phi_e = phi + om1 * t;
        double c1 = std::cos(phi_e), s1 = std::sin(phi_e);
        double cn_a[8], sn_a[8];
        cn_a[0] = 1.0; sn_a[0] = 0.0;
        cn_a[1] = c1;  sn_a[1] = s1;
        for (int k = 2; k <= 7; ++k) {
            cn_a[k] = cn_a[k-1]*c1 - sn_a[k-1]*s1;
            sn_a[k] = sn_a[k-1]*c1 + cn_a[k-1]*s1;
        }

        const int Nn = (int)active_n.size();
        double wv[16], wp[16];
        for (int idx = 0; idx < Nn; ++idx) {
            int n = active_n[idx];
            double cn = cn_a[n], sn = sn_a[n];
            wv[2*idx]     = cn;
            wv[2*idx + 1] = sn;
            wp[2*idx]     = -n * sn;
            wp[2*idx + 1] =  n * cn;
        }

        double u = (Rc - R_min_p) * idr_p;
        double v = (Zc - Z_min_p) * idz_p;
        int ii = (int)u; if (u < 0.0) ii = 0; else if (ii > nrg_p - 2) ii = nrg_p - 2;
        int jj = (int)v; if (v < 0.0) jj = 0; else if (jj > nzg_p - 2) jj = nzg_p - 2;
        double tr = u - ii, tz = v - jj;
        double wr[4], dwr[4], ddwr[4], wz[4], dwz[4], ddwz[4];
        BSpline2D::b3_all(tr, wr, dwr, ddwr);
        BSpline2D::b3_all(tz, wz, dwz, ddwz);

        const int ncs = n_cs;
        const bool need_phi = need_2nd || (om1 != 0.0);
        double V = 0.0, VR = 0.0, VZ = 0.0, VRR = 0.0, VRZ = 0.0, VZZ = 0.0;
        double P = 0.0, PR = 0.0, PZ = 0.0;
        const double *base = cp_cs.data() + (ii * stride_p + jj) * ncs;

        if (need_2nd) {
            if (ncs == 10) {
                for (int a = 0; a < 4; ++a) {
                    const double *row = base + a * stride_p * 10;
                    double sv0 = 0.0, sv1 = 0.0, sv2 = 0.0;
                    double sp0 = 0.0, sp1 = 0.0;
                    for (int b = 0; b < 4; ++b) {
                        const double *p = row + b * 10;
                        double cv  = p[0]*wv[0] + p[1]*wv[1] + p[2]*wv[2] + p[3]*wv[3] + p[4]*wv[4]
                                   + p[5]*wv[5] + p[6]*wv[6] + p[7]*wv[7] + p[8]*wv[8] + p[9]*wv[9];
                        double cp_ = p[0]*wp[0] + p[1]*wp[1] + p[2]*wp[2] + p[3]*wp[3] + p[4]*wp[4]
                                   + p[5]*wp[5] + p[6]*wp[6] + p[7]*wp[7] + p[8]*wp[8] + p[9]*wp[9];
                        sv0 += cv * wz[b];
                        sv1 += cv * dwz[b];
                        sv2 += cv * ddwz[b];
                        sp0 += cp_ * wz[b];
                        sp1 += cp_ * dwz[b];
                    }
                    V   += wr[a]   * sv0;
                    VR  += dwr[a]  * sv0;
                    VZ  += wr[a]   * sv1;
                    VRR += ddwr[a] * sv0;
                    VRZ += dwr[a]  * sv1;
                    VZZ += wr[a]   * sv2;
                    P   += wr[a]   * sp0;
                    PR  += dwr[a]  * sp0;
                    PZ  += wr[a]   * sp1;
                }
            } else {
                for (int a = 0; a < 4; ++a) {
                    const double *row = base + a * stride_p * ncs;
                    double sv0 = 0.0, sv1 = 0.0, sv2 = 0.0;
                    double sp0 = 0.0, sp1 = 0.0;
                    for (int b = 0; b < 4; ++b) {
                        const double *p = row + b * ncs;
                        double cv = 0.0, cp_ = 0.0;
                        for (int m = 0; m < ncs; ++m) {
                            cv  += p[m] * wv[m];
                            cp_ += p[m] * wp[m];
                        }
                        sv0 += cv * wz[b];
                        sv1 += cv * dwz[b];
                        sv2 += cv * ddwz[b];
                        sp0 += cp_ * wz[b];
                        sp1 += cp_ * dwz[b];
                    }
                    V   += wr[a]   * sv0;
                    VR  += dwr[a]  * sv0;
                    VZ  += wr[a]   * sv1;
                    VRR += ddwr[a] * sv0;
                    VRZ += dwr[a]  * sv1;
                    VZZ += wr[a]   * sv2;
                    P   += wr[a]   * sp0;
                    PR  += dwr[a]  * sp0;
                    PZ  += wr[a]   * sp1;
                }
            }
            pt     = pref * V;
            ptR    = pref * VR * idr_p;
            ptZ    = pref * VZ * idz_p;
            ptRR   = pref * VRR * idr_p * idr_p;
            ptRZ   = pref * VRZ * idr_p * idz_p;
            ptZZ   = pref * VZZ * idz_p * idz_p;
            ptPhi  = pref * P;
            ptRPhi = pref * PR * idr_p;
            ptZPhi = pref * PZ * idz_p;
            pt_t   = pref_t * V + pref * (om1 * P);
        } else {
            if (ncs == 10 && !need_phi) {
                for (int a = 0; a < 4; ++a) {
                    const double *row = base + a * stride_p * 10;
                    double sv0 = 0.0, sv1 = 0.0;
                    for (int b = 0; b < 4; ++b) {
                        const double *p = row + b * 10;
                        double cv  = p[0]*wv[0] + p[1]*wv[1] + p[2]*wv[2] + p[3]*wv[3] + p[4]*wv[4]
                                   + p[5]*wv[5] + p[6]*wv[6] + p[7]*wv[7] + p[8]*wv[8] + p[9]*wv[9];
                        sv0 += cv * wz[b];
                        sv1 += cv * dwz[b];
                    }
                    V  += wr[a]  * sv0;
                    VR += dwr[a] * sv0;
                    VZ += wr[a]  * sv1;
                }
            } else {
                for (int a = 0; a < 4; ++a) {
                    const double *row = base + a * stride_p * ncs;
                    double sv0 = 0.0, sv1 = 0.0, sp0 = 0.0;
                    for (int b = 0; b < 4; ++b) {
                        const double *p = row + b * ncs;
                        double cv = 0.0;
                        for (int m = 0; m < ncs; ++m) cv += p[m] * wv[m];
                        sv0 += cv * wz[b];
                        sv1 += cv * dwz[b];
                        if (need_phi) {
                            double cp_ = 0.0;
                            for (int m = 0; m < ncs; ++m) cp_ += p[m] * wp[m];
                            sp0 += cp_ * wz[b];
                        }
                    }
                    V  += wr[a]  * sv0;
                    VR += dwr[a] * sv0;
                    VZ += wr[a]  * sv1;
                    if (need_phi) P += wr[a] * sp0;
                }
            }
            pt    = pref * V;
            ptR   = pref * VR * idr_p;
            ptZ   = pref * VZ * idz_p;
            ptPhi = pref * P;
            pt_t  = pref_t * V + pref * (om1 * P);
        }
    }

    struct BEFull {
        double BR, Bphi, BZ, ER, Ephi, EZ, Bmag;
        double curl_bR, curl_bphi, curl_bZ;
        double gBR, gBphi, gBZ;
        double s_pol;
    };

    inline void eval_BE_full(double R, double phi, double Z, double t, BEFull &o) const {
        double psi, pR, pZ, pRR, pRZ, pZZ, F, dF;
        eq->eval_psi_F(R, Z, psi, pR, pZ, pRR, pRZ, pZZ, F, dF);
        o.s_pol = eq->psi_to_s_pol(psi, R, Z);
        double pt=0, ptR=0, ptZ=0, ptPhi=0, ptRR=0, ptRZ=0, ptZZ=0, ptRPhi=0, ptZPhi=0, pt_t=0;
        if (global_amp != 0.0) {
            eval_psi_tilde(R, phi, Z, t, pt, ptR, ptZ, ptPhi,
                           ptRR, ptRZ, ptZZ, ptRPhi, ptZPhi, pt_t, true);
        }
        double iR = 1.0 / R;
        double psiR = pR + ptR, psiZ = pZ + ptZ;
        o.BR   = -psiZ * iR;
        o.BZ   =  psiR * iR;
        o.Bphi =  F * iR;
        o.Bmag = std::sqrt(o.BR*o.BR + o.Bphi*o.Bphi + o.BZ*o.BZ);

        o.ER = 0.0; o.EZ = 0.0;
        double E3d = (use_E3d && global_amp != 0.0) ? (-pt_t * iR) : 0.0;
        double E0  = 0.0;
        if (E_phi0_max != 0.0) {
            double ramp = 1.0 - std::exp(-std::max(0.0, t) / t_TQ);
            E0 = -E_phi0_max * ramp;
        }
        o.Ephi = E3d + E0;

        double iR2 = iR * iR;
        double dBR_dR   =  psiZ * iR2 - (pRZ + ptRZ) * iR;
        double dBR_dZ   = -(pZZ + ptZZ) * iR;
        double dBR_dphi = -ptZPhi * iR;
        double dBZ_dR   = -psiR * iR2 + (pRR + ptRR) * iR;
        double dBZ_dZ   =  (pRZ + ptRZ) * iR;
        double dBZ_dphi =  ptRPhi * iR;
        double dBphi_dR = -F * iR2 + dF * pR * iR;
        double dBphi_dZ =  dF * pZ * iR;

        double iB = 1.0 / o.Bmag;
        double bR = o.BR * iB, bphi = o.Bphi * iB, bZ = o.BZ * iB;
        o.gBR   = bR * dBR_dR   + bphi * dBphi_dR + bZ * dBZ_dR;
        o.gBZ   = bR * dBR_dZ   + bphi * dBphi_dZ + bZ * dBZ_dZ;
        o.gBphi = (bR * dBR_dphi + bZ * dBZ_dphi) * iR;

        double cBR   = iR * dBZ_dphi - dBphi_dZ;
        double cBphi = dBR_dZ - dBZ_dR;
        double cBZ   = (o.Bphi + R * dBphi_dR - dBR_dphi) * iR;
        o.curl_bR   = (cBR   + (bphi * o.gBZ - bZ * o.gBphi)) * iB;
        o.curl_bphi = (cBphi + (bZ * o.gBR   - bR * o.gBZ))   * iB;
        o.curl_bZ   = (cBZ   + (bR * o.gBphi - bphi * o.gBR)) * iB;
    }

    inline void eval_BE(double R, double phi, double Z, double t,
                        double &BR, double &Bphi, double &BZ,
                        double &ER, double &Ephi, double &EZ,
                        double &Bmag, double &curl_bR, double &curl_bphi, double &curl_bZ,
                        double &gBR, double &gBphi, double &gBZ, bool need_derivs) const {
        double psi=0, pR=0, pZ=0, pRR=0, pRZ=0, pZZ=0, F=0, dF=0;
        if (need_derivs) eq->eval_psi_F(R, Z, psi, pR, pZ, pRR, pRZ, pZZ, F, dF);
        else             eq->eval_psi_F1(R, Z, psi, pR, pZ, F);
        double pt=0, ptR=0, ptZ=0, ptPhi=0, ptRR=0, ptRZ=0, ptZZ=0, ptRPhi=0, ptZPhi=0, pt_t=0;
        if (global_amp != 0.0) {
            eval_psi_tilde(R, phi, Z, t, pt, ptR, ptZ, ptPhi,
                           ptRR, ptRZ, ptZZ, ptRPhi, ptZPhi, pt_t, need_derivs);
        }
        double iR = 1.0 / R;
        double psiR = pR + ptR, psiZ = pZ + ptZ;
        BR   = -psiZ * iR;
        BZ   =  psiR * iR;
        Bphi =  F * iR;
        Bmag = std::sqrt(BR*BR + Bphi*Bphi + BZ*BZ);

        ER = 0.0; EZ = 0.0;
        double E3d = (use_E3d && global_amp != 0.0) ? (-pt_t * iR) : 0.0;
        double E0  = 0.0;
        if (E_phi0_max != 0.0) {
            double ramp = 1.0 - std::exp(-std::max(0.0, t) / t_TQ);
            E0 = -E_phi0_max * ramp;
        }
        Ephi = E3d + E0;

        if (!need_derivs) return;
        double iR2 = iR * iR;
        double dBR_dR   =  psiZ * iR2 - (pRZ + ptRZ) * iR;
        double dBR_dZ   = -(pZZ + ptZZ) * iR;
        double dBR_dphi = -ptZPhi * iR;
        double dBZ_dR   = -psiR * iR2 + (pRR + ptRR) * iR;
        double dBZ_dZ   =  (pRZ + ptRZ) * iR;
        double dBZ_dphi =  ptRPhi * iR;
        double dBphi_dR = -F * iR2 + dF * pR * iR;
        double dBphi_dZ =  dF * pZ * iR;

        double iB = 1.0 / Bmag;
        double bR = BR * iB, bphi = Bphi * iB, bZ = BZ * iB;
        gBR   = bR * dBR_dR   + bphi * dBphi_dR + bZ * dBZ_dR;
        gBZ   = bR * dBR_dZ   + bphi * dBphi_dZ + bZ * dBZ_dZ;
        gBphi = (bR * dBR_dphi + bZ * dBZ_dphi) * iR;

        double cBR   = iR * dBZ_dphi - dBphi_dZ;
        double cBphi = dBR_dZ - dBZ_dR;
        double cBZ   = (Bphi + R * dBphi_dR - dBR_dphi) * iR;
        curl_bR   = (cBR   + (bphi * gBZ - bZ * gBphi)) * iB;
        curl_bphi = (cBphi + (bZ * gBR   - bR * gBZ))   * iB;
        curl_bZ   = (cBZ   + (bR * gBphi - bphi * gBR)) * iB;
    }
};

// ---------------------------------------------------------------------------
// Plasma Collisions (NRL/Stix time-dependent slowing-down & deflection)
// ---------------------------------------------------------------------------
struct CollisionModel {
    double t_TQ = 1.5e-3;
    double Tf_eV = 10.0;
    double ne_post = 1.0e20;   // post-TQ electron density [m^-3]
    double Z_imp = 1.0;        // 1=pure D, 10=fully stripped Ne (or effective ~4-6 partial)
    double n_imp_post = 0.0;   // impurity ion density added in mitigation
    double m_imp = MD;
    bool enable = true;

    static inline double lnL_ae(double ne, double Te_eV, double v) {
        double Te = std::max(0.5, Te_eV);
        double v_te = std::sqrt(2.0 * Te * QE / ME);
        double v_rel = std::sqrt(v*v + v_te*v_te);
        double lD = std::sqrt(EPS0 * Te * QE / (std::max(1e15, ne) * QE * QE));
        double mu = MA * ME / (MA + ME);
        double b_cl = 2.0 * QE * QE / (4.0 * PI * EPS0 * mu * v_rel * v_rel);
        double b_q = HBAR / (2.0 * mu * v_rel);
        return std::max(2.0, std::log(lD / std::max(b_cl, b_q)));
    }
    static inline double lnL_ai(double ne, double Te_eV, double v, double Zi, double mi) {
        double Te = std::max(0.5, Te_eV);
        double lD = std::sqrt(EPS0 * Te * QE / (std::max(1e15, ne) * QE * QE));
        double mu = MA * mi / (MA + mi);
        double b_cl = 2.0 * Zi * QE * QE / (4.0 * PI * EPS0 * mu * std::max(v*v, 1e8));
        double b_q = HBAR / (2.0 * mu * std::max(v, 1e4));
        return std::max(2.0, std::log(lD / std::max(b_cl, b_q)));
    }

    // Returns drag rate nu_v = (1/tau_s)*(1 + (v_c/v)^3) [1/s] and deflection rate nu_D [1/s]
    inline void rates(const Equilibrium &eq, double s_pol, double t, double v,
                      double &nu_v, double &nu_D, double &Te_now, double &ne_now) const {
        if (!enable) { nu_v = nu_D = 0.0; Te_now = Tf_eV; ne_now = eq.ne0; return; }
        double Te0 = eq.Te_profile_eV(s_pol);
        double Ti0 = eq.Ti_profile_eV(s_pol);
        double ne0 = eq.ne_profile(s_pol);
        double ex = std::exp(-std::max(0.0, t) / t_TQ);
        Te_now = Tf_eV + (Te0 - Tf_eV) * ex;
        double Ti_now = Tf_eV + (Ti0 - Tf_eV) * ex;
        (void)Ti_now;
        double nramp = 1.0 - std::exp(-std::max(0.0, t) / (0.3 * t_TQ));
        ne_now = ne0 + std::max(0.0, ne_post - ne0) * nramp;
        double v_te = std::sqrt(2.0 * Te_now * QE / ME);
        double lnLe = lnL_ae(ne_now, Te_now, v);
        // Electron drag: tau_s^-1 = (16 sqrt(pi) Z_a^2 e^4 ne lnLe) / (3 (4pi eps0)^2 m_a m_e v_te^3)
        // Wait: handle cold regime v >> v_te!
        // Exact Chandrasekhar function psi(x) = erf(x) - (2/sqrt(pi)) x exp(-x^2) for x = v/v_te!
        // Note: Lier 2023 Eq. (1)-(2) assumes x << 1 (psi ~ 4/(3 sqrt(pi)) x^3);
        // for cold post-TQ plasma Te=10 eV, v_te = 1.87e6 m/s < v_a0 = 1.30e7 m/s (x ~ 7 >> 1!!),
        // so psi(x) -> 1 instead of x^3!! Using exact Chandrasekhar psi(x) avoids over-estimating
        // electron drag by x^3 ~ 300x in cold post-TQ plasmas!! HUGE physics catch!!
        double x = v / v_te;
        double psi_x;
        if (x < 0.05) {
            psi_x = (4.0 / (3.0 * std::sqrt(PI))) * x * x * x;
        } else if (x > 5.0) {
            psi_x = 1.0;
        } else {
            psi_x = std::erf(x) - (2.0 / std::sqrt(PI)) * x * std::exp(-x * x);
        }
        // General electron drag: dv/dt|_e = - (Z_a^2 e^4 ne lnLe) / (4 pi eps0^2 m_a m_e v^2) * psi(x)
        // Check limit x << 1: psi/(v^2) = 4/(3 sqrt(pi)) v / v_te^3 => dv/dt = - v * [4 e^4 Z_a^2 ne lnLe / (3 sqrt(pi) (4pi eps0^2)?)]
        // Careful with 4pi eps0 factor!
        // Standard formula: dv/dt|_e = - (4 pi ne Z_a^2 e^4 lnLe / ((4 pi eps0)^2 m_a m_e v^2)) * (1 + me/ma) * psi(x)
        // Check x << 1: 4*pi / (4pi eps0)^2 * 4/(3 sqrt(pi)) = 16 sqrt(pi) / (3 (4pi eps0)^2) -> MATCHES Lier Eq. (2) EXACTLY!!
        double pref_e = (4.0 * PI * 4.0 * std::pow(QE, 4) * ne_now * lnLe) /
                        (std::pow(4.0 * PI * EPS0, 2) * MA * ME);
        double v2 = std::max(v * v, 1e8);
        double v3 = v2 * std::max(v, 1e4);
        double nu_ve = (pref_e / v3) * psi_x; // so dv/dt|_e = -nu_ve * v!

        // Ion drag & pitch-angle deflection (assuming v >> v_ti, psi_i = 1)
        // Pure DT pre-TQ + injected D (or Ne) post-TQ
        double n_D_inj = std::max(0.0, ne_post - ne0) * nramp;
        double n_DT = eq.f_DT * ne0;
        double n_D = 0.5 * n_DT + ((Z_imp <= 1.5) ? n_D_inj : 0.0);
        double n_T = 0.5 * n_DT;
        double n_Z = (Z_imp > 1.5) ? (n_D_inj / Z_imp) : 0.0;
        double lnLi = lnL_ai(ne_now, Te_now, v, 1.0, MD);
        double pref_i_base = (4.0 * PI * 4.0 * std::pow(QE, 4)) /
                             (std::pow(4.0 * PI * EPS0, 2) * MA);
        double sum_drag = n_D * lnLi / MD + n_T * lnLi / MT;
        double sum_scat = n_D * lnLi + n_T * lnLi;
        if (n_Z > 0.0) {
            double lnLZ = lnL_ai(ne_now, Te_now, v, Z_imp, m_imp);
            sum_drag += n_Z * Z_imp * Z_imp * lnLZ / m_imp;
            sum_scat += n_Z * Z_imp * Z_imp * lnLZ;
        }
        double nu_vi = (pref_i_base * sum_drag) / v3;
        nu_D = (pref_i_base * sum_scat / MA) / v3; // exact deflection frequency (2*nu_perp = nu_D)
        nu_v = nu_ve + nu_vi;
    }
};

// ---------------------------------------------------------------------------
// Bosch-Hale D-T reactivity [m^3/s]
// ---------------------------------------------------------------------------
static double bosch_hale_dt(double T_keV) {
    if (T_keV < 0.05) return 0.0;
    const double BG = 34.3827, mrc2 = 1124656.0;
    const double C1=1.17302e-9, C2=1.51361e-2, C3=7.51886e-2, C4=4.60643e-3,
                 C5=1.35000e-2, C6=-1.06750e-4, C7=1.36600e-5;
    double num = T_keV * (C2 + T_keV * (C4 + T_keV * C6));
    double den = 1.0 + T_keV * (C3 + T_keV * (C5 + T_keV * C7));
    double theta = T_keV / (1.0 - num / den);
    double xi = std::pow(BG * BG / (4.0 * theta), 1.0 / 3.0);
    return C1 * theta * std::sqrt(xi / (mrc2 * T_keV * T_keV * T_keV)) * std::exp(-3.0 * xi) * 1e-6;
}

// ---------------------------------------------------------------------------
// Guiding-center RHS in cylindrical (R, phi, Z, u_par)
// ---------------------------------------------------------------------------
struct GCState { double R, phi, Z, upar; };

static inline GCState gc_rhs_from_be(const Field3D::BEFull &be, double R, double upar,
                                     double mu, double q_m, bool rel, double &E_dot_v) {
    double iB = 1.0 / be.Bmag;
    double bR = be.BR * iB, bphi = be.Bphi * iB, bZ = be.BZ * iB;
    double gamma = rel ? std::sqrt(1.0 + (upar * upar + 2.0 * mu * be.Bmag / MA) / C2) : 1.0;
    double ig = 1.0 / gamma;
    double fac = upar / q_m; // m * u_par / q
    double BsR   = be.BR   + fac * be.curl_bR;
    double Bsphi = be.Bphi + fac * be.curl_bphi;
    double BsZ   = be.BZ   + fac * be.curl_bZ;
    double Bspar = bR * BsR + bphi * Bsphi + bZ * BsZ;
    double iBsp = 1.0 / Bspar;

    double ExbR   = be.Ephi * bZ - be.EZ * bphi;
    double Exbphi = be.EZ * bR   - be.ER * bZ;
    double ExbZ   = be.ER * bphi - be.Ephi * bR;

    double bxgR   = bphi * be.gBZ - bZ * be.gBphi;
    double bxgphi = bZ * be.gBR   - bR * be.gBZ;
    double bxgZ   = bR * be.gBphi - bphi * be.gBR;

    double mgq = (mu * ig) / (2.0 * QE);
    double vR   = iBsp * (upar * ig * BsR   + ExbR   + mgq * bxgR);
    double vphi = iBsp * (upar * ig * Bsphi + Exbphi + mgq * bxgphi);
    double vZ   = iBsp * (upar * ig * BsZ   + ExbZ   + mgq * bxgZ);

    double fR   = 2.0 * QE * be.ER   - mu * ig * be.gBR;
    double fphi = 2.0 * QE * be.Ephi - mu * ig * be.gBphi;
    double fZ   = 2.0 * QE * be.EZ   - mu * ig * be.gBZ;
    double dupar = (iBsp / MA) * (BsR * fR + Bsphi * fphi + BsZ * fZ);
    E_dot_v = 2.0 * QE * (vR * be.ER + vphi * be.Ephi + vZ * be.EZ);
    return {vR, vphi / R, vZ, dupar};
}

static inline GCState gc_rhs(const Field3D &fld, const GCState &y, double mu, double t,
                             double q_m, bool rel, double &E_dot_v) {
    Field3D::BEFull be;
    fld.eval_BE_full(y.R, y.phi, y.Z, t, be);
    return gc_rhs_from_be(be, y.R, y.upar, mu, q_m, rel, E_dot_v);
}

// ---------------------------------------------------------------------------
// Initial alpha sample generator (unbiased over exact slowing-down f0(r, v))
// ---------------------------------------------------------------------------
struct AlphaInit {
    double R, phi, Z, v, xi, gyro;
    double s_pol;
};

struct AlphaSampler {
    double R_lo, R_hi, Z_lo, Z_hi;
    int nr = 100, nz = 120;
    std::vector<double> cdf, s_tab, vc_tab, ne_tab, Te_tab;
    double N_alpha_total = 0.0, W_alpha_total = 0.0, P_alpha_total = 0.0, W_th_total = 0.0;
    double v_a0 = 0.0;

    void build(const Equilibrium &eq, bool mono_35, bool bulk_thermal = false) {
        v_a0 = std::sqrt(2.0 * E_ALPHA0 / MA);
        R_lo = (eq.device == "iter") ? 4.15 : (eq.R0 - eq.a_min);
        R_hi = (eq.device == "iter") ? 8.25 : (eq.R0 + eq.a_min);
        Z_lo = (eq.device == "iter") ? -3.85 : (-eq.a_min);
        Z_hi = (eq.device == "iter") ? 3.55 : eq.a_min;
        double dr = (R_hi - R_lo) / nr, dz = (Z_hi - Z_lo) / nz;
        cdf.assign(nr * nz, 0.0);
        s_tab.assign(nr * nz, 1.0);
        vc_tab.assign(nr * nz, 1e6);
        ne_tab.assign(nr * nz, 1e19);
        Te_tab.assign(nr * nz, 1000.0);

        double Z1 = 0.5*(MA/MD) + 0.5*(MA/MT);
        double c_vc = std::pow(0.75 * std::sqrt(PI) * (ME / MA) * Z1, 1.0 / 3.0);
        double sum_n = 0.0, sum_w = 0.0, sum_p = 0.0, sum_th = 0.0;
        for (int i = 0; i < nr; ++i) {
            double R = R_lo + (i + 0.5) * dr;
            for (int j = 0; j < nz; ++j) {
                double Z = Z_lo + (j + 0.5) * dz;
                int k = i * nz + j;
                double rho = eq.rho_pol(R, Z);
                double s = rho * rho;
                s_tab[k] = s;
                if (s >= 0.99 || (eq.device == "iter" && Z < eq.Z_X)) {
                    cdf[k] = sum_n;
                    continue;
                }
                double ne = eq.ne_profile(s);
                double Te_eV = eq.Te_profile_eV(s);
                double Ti_eV = eq.Ti_profile_eV(s);
                double nD = 0.5 * eq.f_DT * ne, nT = 0.5 * eq.f_DT * ne;
                double sv = bosch_hale_dt(Ti_eV * 1e-3);
                double R_DT = nD * nT * sv;
                double v_te = std::sqrt(2.0 * Te_eV * QE / ME);
                double vc = c_vc * v_te;
                double lnLe = CollisionModel::lnL_ae(ne, Te_eV, 0.7 * v_a0);
                double tau_s = 3.0 * std::pow(4.0*PI*EPS0, 2) * MA * ME * v_te*v_te*v_te /
                               (16.0 * std::sqrt(PI) * 4.0 * std::pow(QE, 4) * ne * lnLe);
                double dV = TWOPI * R * dr * dz;
                double n_a = (R_DT * tau_s / 3.0) * std::log(1.0 + std::pow(v_a0 / vc, 3.0));
                // Exact energy density integral
                double xc = vc / v_a0;
                double IE = 0.0; const int nu = 64; double du = 1.0 / nu;
                for (int q = 0; q < nu; ++q) {
                    double u = (q + 0.5) * du;
                    IE += (u*u*u*u / (u*u*u + xc*xc*xc)) * du;
                }
                double w_a = R_DT * tau_s * E_ALPHA0 * IE;
                vc_tab[k] = vc; ne_tab[k] = ne; Te_tab[k] = Te_eV;
                double ni = (eq.device == "iter" ? 0.90 : 1.0) * ne;
                double w_th = 1.5 * (ne * Te_eV + ni * Ti_eV) * QE;
                double wt = bulk_thermal ? (w_th / E_ALPHA0) : (mono_35 ? (w_a / E_ALPHA0) : n_a);
                sum_n += wt * dV;
                sum_w += w_a * dV;
                sum_p += R_DT * E_ALPHA0 * dV;
                sum_th += w_th * dV;
                cdf[k] = sum_n;
            }
        }
        N_alpha_total = sum_n;
        W_alpha_total = sum_w;
        P_alpha_total = sum_p;
        W_th_total = sum_th;
        for (auto &v : cdf) v /= sum_n;
    }

    AlphaInit sample(RNG &rng, const Equilibrium &eq, bool mono_35, bool bulk_thermal = false) const {
        double u = rng.uni();
        int k = (int)(std::lower_bound(cdf.begin(), cdf.end(), u) - cdf.begin());
        if (k >= nr * nz) k = nr * nz - 1;
        int i = k / nz, j = k % nz;
        double dr = (R_hi - R_lo) / nr, dz = (Z_hi - Z_lo) / nz;
        double R = R_lo + (i + rng.uni()) * dr;
        double Z = Z_lo + (j + rng.uni()) * dz;
        double phi = TWOPI * rng.uni();
        double xi = 2.0 * rng.uni() - 1.0;
        double gyro = TWOPI * rng.uni();
        double v = v_a0;
        if (bulk_thermal) {
            // Relativistic thermal electron speed at local Te(R,Z) for conductive bulk-TQ proxy
            double g_te = 1.0 + (Te_tab[k] * QE) / (ME * C2);
            v = CLIGHT * std::sqrt(std::max(0.0, 1.0 - 1.0 / (g_te * g_te)));
        } else if (!mono_35) {
            // Exact inverse-CDF of f(v) ~ v^2 / (v^3 + vc^3) on [0, v_a0]!
            double vc = vc_tab[k];
            double vc3 = vc * vc * vc;
            double va3 = v_a0 * v_a0 * v_a0;
            double w = rng.uni();
            double v3 = vc3 * (std::pow(1.0 + va3 / vc3, w) - 1.0);
            v = std::cbrt(std::max(0.0, v3));
            double v_min = std::sqrt(6.0 * Te_tab[k] * QE / MA);
            v = std::max(v, v_min);
        }
        double rho = eq.rho_pol(R, Z);
        return {R, phi, Z, v, xi, gyro, rho * rho};
    }
};

// ---------------------------------------------------------------------------
// Command-line configuration
// ---------------------------------------------------------------------------
struct Config {
    std::string eq_path = "iter_eq.bin";
    std::string device = "iter";       // iter | tftr | rr_cyl
    std::string pusher = "gc";         // gc | boris | zow
    std::string topo = "global";       // axisym | core | global | lown | barrier | global_n1 | global_rot | global_narrow | global_wide
    std::string out_prefix = "run";
    double dB_rms = 1e-3;
    double t_TQ = 1.5e-3;
    double t_end = 6.0e-3;
    double dt = 1.0e-7;                // s (for gc/zow: 1e-7 s; for boris: 1e-9 s)
    int N_particles = 10000;
    uint64_t seed = 12345;
    uint64_t phase_seed = 42;
    double Tf_eV = 10.0;
    double ne_post = 1.0e20;
    double Z_imp = 1.0;
    double E_phi0 = 0.0;               // [V/m]
    double f_rot = 0.0;                // [Hz]
    bool const_B = false;
    bool use_E3d = true;
    bool collisions = true;
    bool mono_35 = false;
    bool rel_gc = true;
    bool dump_hits = false;
    bool dump_poincare = false;
    bool rr_bench = false;
    bool test_limits = false;
    double init_rho = -1.0;            // for rr_bench / single-radius tests
    double init_E_keV = -1.0;          // for rr_bench (e.g. test electrons/ions)
    bool test_electron = false;
    bool bulk_thermal = false;
};

static Config parse_args(int argc, char **argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--eq") c.eq_path = next();
        else if (a == "--device") c.device = next();
        else if (a == "--pusher") c.pusher = next();
        else if (a == "--topo") c.topo = next();
        else if (a == "--out") c.out_prefix = next();
        else if (a == "--dB") c.dB_rms = std::stod(next());
        else if (a == "--tTQ") c.t_TQ = std::stod(next());
        else if (a == "--tend") c.t_end = std::stod(next());
        else if (a == "--dt") c.dt = std::stod(next());
        else if (a == "--N") c.N_particles = std::stoi(next());
        else if (a == "--seed") c.seed = std::stoull(next());
        else if (a == "--phase_seed") c.phase_seed = std::stoull(next());
        else if (a == "--Tf") c.Tf_eV = std::stod(next());
        else if (a == "--ne_post") c.ne_post = std::stod(next());
        else if (a == "--Z_imp") c.Z_imp = std::stod(next());
        else if (a == "--Ephi0") c.E_phi0 = std::stod(next());
        else if (a == "--frot") c.f_rot = std::stod(next());
        else if (a == "--const_B") c.const_B = true;
        else if (a == "--no_E3d") c.use_E3d = false;
        else if (a == "--no_coll") c.collisions = false;
        else if (a == "--mono_35") c.mono_35 = true;
        else if (a == "--dump_hits") c.dump_hits = true;
        else if (a == "--dump_poincare") c.dump_poincare = true;
        else if (a == "--rr_bench") c.rr_bench = true;
        else if (a == "--test_limits") c.test_limits = true;
        else if (a == "--init_rho") c.init_rho = std::stod(next());
        else if (a == "--init_E_keV") c.init_E_keV = std::stod(next());
        else if (a == "--test_electron") c.test_electron = true;
        else if (a == "--bulk_thermal") c.bulk_thermal = true;
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(1); }
    }
    return c;
}

// ---------------------------------------------------------------------------
// Built-in Physics Verification Suite (--test_limits)
// ---------------------------------------------------------------------------
static int run_verification(const Equilibrium &eq, const Field3D &fld) {
    std::cout << "=== BUILT-IN PHYSICS VERIFICATION ===\n";
    // 1. Divergence-free check of total B = B0 + dB (central FD, h = 1e-5 m)
    RNG rng(999);
    double max_div_rel = 0.0;
    for (int k = 0; k < 200; ++k) {
        double R = eq.R_ax + (rng.uni() - 0.5) * 3.0;
        double Z = eq.Z_ax + (rng.uni() - 0.5) * 4.5;
        double phi = TWOPI * rng.uni();
        if (!eq.is_inside(R, Z)) continue;
        double h = 1e-4, hphi = 1e-4 / R;
        double t = 0.5 * fld.t_TQ;
        auto B_at = [&](double rr, double pp, double zz, double &br, double &bp, double &bz) {
            double er, ep, ez, bm, c1, c2, c3, g1, g2, g3;
            fld.eval_BE(rr, pp, zz, t, br, bp, bz, er, ep, ez, bm, c1, c2, c3, g1, g2, g3, false);
        };
        double brp, bpp, bzp, brm, bpm, bzm, br0, bp0, bz0;
        B_at(R+h, phi, Z, brp, bpp, bzp); B_at(R-h, phi, Z, brm, bpm, bzm);
        double dRBR = ((R+h)*brp - (R-h)*brm) / (2.0 * h * R);
        B_at(R, phi+hphi, Z, brp, bpp, bzp); B_at(R, phi-hphi, Z, brm, bpm, bzm);
        double dPBP = (bpp - bpm) / (2.0 * hphi * R);
        B_at(R, phi, Z+h, brp, bpp, bzp); B_at(R, phi, Z-h, brm, bpm, bzm);
        double dZBZ = (bzp - bzm) / (2.0 * h);
        B_at(R, phi, Z, br0, bp0, bz0);
        double bm = std::sqrt(br0*br0 + bp0*bp0 + bz0*bz0);
        double div_rel = std::abs(dRBR + dPBP + dZBZ) * eq.a_min / bm;
        max_div_rel = std::max(max_div_rel, div_rel);
    }
    // Also verify true RMS radial dB_r / B0 across 5 radial bins!
    double r_s2[5] = {0,0,0,0,0}; int r_c[5] = {0,0,0,0,0};
    double sum_db2 = 0.0; int cnt_db = 0;
    double kap_e = (eq.device == "iter") ? 1.69 : 1.0;
    for (int k = 0; k < 2000; ++k) {
        double R = eq.R_ax + (rng.uni()-0.5)*3.6, Z = eq.Z_ax + (rng.uni()-0.5)*5.6, phi = TWOPI*rng.uni();
        if (!eq.is_inside(R, Z)) continue;
        double psi, pR, pZ, pRR, pRZ, pZZ, F, dF;
        eq.eval_psi_F(R, Z, psi, pR, pZ, pRR, pRZ, pZZ, F, dF);
        double gp = std::hypot(pR, pZ); if (gp < 1e-8) continue;
        double rho = eq.rho_pol(R, Z);
        if (rho < 0.05 || rho > 1.0) continue;
        double dBR, dBZ; fld.eval_dB_raw(R, phi, Z, 0.5*fld.t_TQ, dBR, dBZ);
        double dBr = (dBR * pR + dBZ * pZ) / gp;
        int b = std::min(4, (int)(rho / 0.2));
        r_s2[b] += dBr * dBr; ++r_c[b];
        if (rho >= 0.18 && rho <= 0.96) { sum_db2 += dBr*dBr; ++cnt_db; }
    }
    std::cout << "[CHK 1] Max normalized |div B| * a / B = " << max_div_rel << "\n";
    std::cout << "[CHK 1b] Field3D topo=" << fld.topo << " modes=" << fld.modes.size()
              << " target dB_r/B0=" << fld.dB_target << " measured_rms=" << std::sqrt(sum_db2/std::max(1,cnt_db))/eq.B0
              << " global_amp=" << fld.global_amp << "\n";
    std::cout << "[CHK 1c] dB_r/B0 profile [rho 0-0.2, 0.2-0.4, 0.4-0.6, 0.6-0.8, 0.8-1.0]: ";
    for (int b = 0; b < 5; ++b) std::cout << std::sqrt(r_s2[b]/std::max(1,r_c[b]))/eq.B0 << (b<4?", ":"\n");

    // 2. Axisymmetric static conservation of E and canonical momentum P_phi for GC & Boris!
    Field3D ax; ax.build(eq, "axisym", 0.0, 1.5e-3, true, false, 0.0, 0.0, 1);
    double R0 = eq.R_ax + 0.7, phi0 = 0.3, Z0 = eq.Z_ax + 0.2;
    double v0 = std::sqrt(2.0 * E_ALPHA0 / MA);
    double xi0 = 0.55; // passing/barely trapped test
    double BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3;
    ax.eval_BE(R0, phi0, Z0, 0.0, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
    double up0 = v0 * xi0, uperp0 = v0 * std::sqrt(1.0 - xi0*xi0);
    double mu = 0.5 * MA * uperp0 * uperp0 / Bm;
    double q_m = (2.0 * QE) / MA;
    double psi0, pR, pZ, pRR, pRZ, pZZ, F, dF;
    eq.eval_psi_F(R0, Z0, psi0, pR, pZ, pRR, pRZ, pZZ, F, dF);
    double Pphi0 = MA * R0 * up0 * (Bp / Bm) + 2.0 * QE * psi0;
    double E0 = 0.5 * MA * v0 * v0;
    GCState st = {R0, phi0, Z0, up0};
    double dt_gc = 5e-8, max_dE_gc = 0.0, max_dP_gc = 0.0;
    for (int step = 0; step < 2000; ++step) { // 0.1 ms = ~25 toroidal transits!
        double edv;
        auto k1 = gc_rhs(ax, st, mu, 0.0, q_m, false, edv);
        auto k2 = gc_rhs(ax, {st.R+0.5*dt_gc*k1.R, st.phi+0.5*dt_gc*k1.phi, st.Z+0.5*dt_gc*k1.Z, st.upar+0.5*dt_gc*k1.upar}, mu, 0.0, q_m, false, edv);
        auto k3 = gc_rhs(ax, {st.R+0.5*dt_gc*k2.R, st.phi+0.5*dt_gc*k2.phi, st.Z+0.5*dt_gc*k2.Z, st.upar+0.5*dt_gc*k2.upar}, mu, 0.0, q_m, false, edv);
        auto k4 = gc_rhs(ax, {st.R+dt_gc*k3.R, st.phi+dt_gc*k3.phi, st.Z+dt_gc*k3.Z, st.upar+dt_gc*k3.upar}, mu, 0.0, q_m, false, edv);
        st.R    += (dt_gc/6.0)*(k1.R    + 2*k2.R    + 2*k3.R    + k4.R);
        st.phi  += (dt_gc/6.0)*(k1.phi  + 2*k2.phi  + 2*k3.phi  + k4.phi);
        st.Z    += (dt_gc/6.0)*(k1.Z    + 2*k2.Z    + 2*k3.Z    + k4.Z);
        st.upar += (dt_gc/6.0)*(k1.upar + 2*k2.upar + 2*k3.upar + k4.upar);
        ax.eval_BE(st.R, st.phi, st.Z, 0.0, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
        eq.eval_psi_F(st.R, st.Z, psi0, pR, pZ, pRR, pRZ, pZZ, F, dF);
        double E = 0.5 * MA * st.upar * st.upar + mu * Bm;
        double Pp = MA * st.R * st.upar * (Bp / Bm) + 2.0 * QE * psi0;
        max_dE_gc = std::max(max_dE_gc, std::abs(E - E0) / E0);
        max_dP_gc = std::max(max_dP_gc, std::abs(Pp - Pphi0) / std::abs(Pphi0));
    }
    std::cout << "[CHK 2a] GC axisymmetric (0.1 ms, dt=50ns): max |dE|/E0 = " << max_dE_gc
              << ", max |dP_phi|/|P_phi0| = " << max_dP_gc << "\n";

    // Check Boris E and P_phi conservation (50 us, dt = 0.5 ns) — re-eval B at (R0, Z0)!
    ax.eval_BE(R0, phi0, Z0, 0.0, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
    double x = R0 * std::cos(phi0), y = R0 * std::sin(phi0), z = Z0;
    double bR = BR/Bm, bph = Bp/Bm, bZ = BZ/Bm;
    double en = std::hypot(bph, bR);
    double vR = up0 * bR + uperp0 * (-bph/en);
    double vph = up0 * bph + uperp0 * (bR/en);
    double vZ = up0 * bZ;
    double vx = vR*std::cos(phi0) - vph*std::sin(phi0);
    double vy = vR*std::sin(phi0) + vph*std::cos(phi0);
    double vz = vZ;
    double dt_b = 0.5e-9, max_dE_b = 0.0, max_dP_b = 0.0;
    eq.eval_psi_F(R0, Z0, psi0, pR, pZ, pRR, pRZ, pZZ, F, dF);
    double Pphi_b0 = MA * R0 * vph + 2.0 * QE * psi0;
    // Half-step back-kick v to t = -dt/2 for exact leapfrog sync
    {
        double cp = std::cos(phi0), sp = std::sin(phi0);
        double Bx = BR*cp - Bp*sp, By = BR*sp + Bp*cp, Bz_ = BZ;
        double qm_dt4 = -0.25 * q_m * dt_b;
        double tx = qm_dt4 * Bx, ty = qm_dt4 * By, tz = qm_dt4 * Bz_;
        double sf = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
        double vpx = vx + (vy*tz - vz*ty), vpy = vy + (vz*tx - vx*tz), vpz = vz + (vx*ty - vy*tx);
        vx += sf*(vpy*tz - vpz*ty); vy += sf*(vpz*tx - vpx*tz); vz += sf*(vpx*ty - vpy*tx);
    }
    for (int step = 0; step < 100000; ++step) {
        double rr = std::hypot(x, y), pp = std::atan2(y, x);
        double cp = x / rr, sp = y / rr;
        ax.eval_BE(rr, pp, z, 0.0, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
        double Bx = BR*cp - Bp*sp, By = BR*sp + Bp*cp, Bz_ = BZ;
        double qm_dt2 = 0.5 * q_m * dt_b;
        double tx = qm_dt2 * Bx, ty = qm_dt2 * By, tz = qm_dt2 * Bz_;
        double t2 = tx*tx + ty*ty + tz*tz;
        double sf = 2.0 / (1.0 + t2);
        double sx = sf * tx, sy = sf * ty, sz = sf * tz;
        double vpx = vx + (vy*tz - vz*ty);
        double vpy = vy + (vz*tx - vx*tz);
        double vpz = vz + (vx*ty - vy*tx);
        vx += (vpy*sz - vpz*sy);
        vy += (vpz*sx - vpx*sz);
        vz += (vpx*sy - vpy*sx);
        x += vx * dt_b; y += vy * dt_b; z += vz * dt_b;
        if (step % 500 == 0) {
            // Rewind x by 0.5*dt*v to synchronize x(t) and v(t) (Boris leapfrog!)
            double xs = x - 0.5*vx*dt_b, ys = y - 0.5*vy*dt_b, zs = z - 0.5*vz*dt_b;
            rr = std::hypot(xs, ys); cp = xs/rr; sp = ys/rr;
            double vph_n = -vx*sp + vy*cp;
            eq.eval_psi_F(rr, zs, psi0, pR, pZ, pRR, pRZ, pZZ, F, dF);
            double E = 0.5 * MA * (vx*vx + vy*vy + vz*vz);
            double Pp = MA * rr * vph_n + 2.0 * QE * psi0;
            max_dE_b = std::max(max_dE_b, std::abs(E - E0) / E0);
            max_dP_b = std::max(max_dP_b, std::abs(Pp - Pphi_b0) / std::abs(Pphi_b0));
        }
    }
    std::cout << "[CHK 2b] Boris axisymmetric (50 us, dt=0.5ns): max |dE|/E0 = " << max_dE_b
              << ", max |dP_phi|/|P_phi0| = " << max_dP_b << "\n";

    // 3. Classical slowing-down time check (hot plasma, Te=24.7 keV, ne=1e20) vs NRL formula
    CollisionModel cm; cm.enable = true; cm.t_TQ = 100.0; cm.Tf_eV = 24700.0; cm.ne_post = 1e20;
    double nu_v, nu_D, Te_n, ne_n;
    cm.rates(eq, 0.0, 0.0, 0.5 * std::sqrt(2.0 * E_ALPHA0 / MA), nu_v, nu_D, Te_n, ne_n);
    double taus_code = 1.0 / (nu_v - 0.0); // includes small ion drag
    // Pure electron check at low v (v = 0.1*v_te):
    double v_te0 = std::sqrt(2.0 * 24700.0 * QE / ME);
    double lnL0 = CollisionModel::lnL_ae(1e20, 24700.0, 0.1 * v_te0);
    double tau_s_analytic = 3.0 * std::pow(4.0*PI*EPS0,2) * MA * ME * v_te0*v_te0*v_te0 /
                            (16.0 * std::sqrt(PI) * 4.0 * std::pow(QE,4) * 1e20 * lnL0);
    std::cout << "[CHK 3] Hot core (24.7 keV, 1e20): analytic tau_s = " << tau_s_analytic
              << " s (lnL=" << lnL0 << "), code 1/nu_v at 0.5*v_a0 = " << taus_code << " s\n";

    // 4. Cold post-TQ (10 eV, 1e20 and 1e21) thermalization time check vs Lier 2023 Sec. 5!
    // Lier 2023: t_therm ~ 6*t_TQ at 1e20 (t_TQ=1 ms -> 6 ms), ~ 4.5*t_TQ at 1e21!
    for (double nep : {1e20, 1e21}) {
        CollisionModel c2_; c2_.enable = true; c2_.t_TQ = 1.0e-3; c2_.Tf_eV = 10.0; c2_.ne_post = nep;
        double v = std::sqrt(2.0 * E_ALPHA0 / MA), dtc = 1e-6, t = 0.0;
        while (t < 15e-3 && 0.5*MA*v*v > 0.01*E_ALPHA0) {
            c2_.rates(eq, 0.0, t, v, nu_v, nu_D, Te_n, ne_n);
            v *= std::exp(-nu_v * dtc);
            t += dtc;
        }
        std::cout << "[CHK 4] Cold post-TQ alpha thermalize (E->1%, tTQ=1ms, Tf=10eV, ne_post="
                  << nep << "): t = " << t*1e3 << " ms (E_end=" << 0.5*MA*v*v/(1e3*QE) << " keV)\n";
    }

    // 5. Ion grad-B drift sign check (should be DOWNWARD < 0 for B_phi < 0!)
    auto k0 = gc_rhs(ax, {eq.R_ax + 1.0, 0.0, 0.0, 0.0}, mu, 0.0, q_m, false, g1);
    std::cout << "[CHK 5] Trapped alpha grad-B drift v_Z at outer midplane = " << k0.Z
              << " m/s (expect < 0 toward lower X-point!)\n";

    // 6. Faraday's law check on 3D time-varying field: |curl(E_3D) + dB/dt|
    if (fld.global_amp != 0.0 && fld.use_E3d && !fld.const_B) {
        double max_far = 0.0;
        double h = 1e-3, dt_f = 1e-6;
        for (int k = 0; k < 50; ++k) {
            double R = eq.R_ax + (rng.uni()-0.5)*2.0, Z = eq.Z_ax + (rng.uni()-0.5)*3.0, phi = TWOPI*rng.uni();
            if (!eq.is_inside(R, Z)) continue;
            double t = 0.1 * fld.t_TQ; // during ramp!
            double brp,bpp,bzp,brm,bpm,bzm,erp,epp,ezp,erm,epm,ezm,bm,c1_,c2_,c3_,g1_,g2_,g3_;
            fld.eval_BE(R, phi, Z, t+dt_f, brp,bpp,bzp, erp,epp,ezp, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            fld.eval_BE(R, phi, Z, t-dt_f, brm,bpm,bzm, erm,epm,ezm, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            double dBRdt = (brp - brm)/(2*dt_f), dBZdt = (bzp - bzm)/(2*dt_f);
            fld.eval_BE(R, phi, Z+h, t, brp,bpp,bzp, erp,epp,ezp, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            fld.eval_BE(R, phi, Z-h, t, brm,bpm,bzm, erm,epm,ezm, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            double cER = -(epp - epm)/(2*h);
            fld.eval_BE(R+h, phi, Z, t, brp,bpp,bzp, erp,epp,ezp, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            fld.eval_BE(R-h, phi, Z, t, brm,bpm,bzm, erm,epm,ezm, bm,c1_,c2_,c3_,g1_,g2_,g3_, false);
            double cEZ = ((R+h)*epp - (R-h)*epm)/(2*h*R);
            double ref = std::max(1e-6, std::hypot(dBRdt, dBZdt));
            max_far = std::max(max_far, std::hypot(cER + dBRdt, cEZ + dBZdt) / ref);
        }
        std::cout << "[CHK 6] Faraday |curl(E_3D) + dB/dt| / |dB/dt| (during ramp) = " << max_far << "\n";
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Poincaré field-line trace dump (validates island widths & stochasticity!)
// ---------------------------------------------------------------------------
static void dump_poincare(const Equilibrium &eq, const Field3D &fld, const std::string &path) {
    std::ofstream f(path);
    f << "seed_idx,R,Z,turn\n";
    int nseeds = 24;
    int nturns = 160;
    double dphi = TWOPI / 120.0;
    double t = 0.5 * fld.t_TQ;
    for (int s = 0; s < nseeds; ++s) {
        double R = eq.R_ax + 0.10 + (1.72 - 0.10) * s / (nseeds - 1);
        double Z = eq.Z_ax;
        double phi = 0.0;
        for (int turn = 0; turn < nturns; ++turn) {
            bool alive = true;
            for (int k = 0; k < 120; ++k) {
                auto rhs = [&](double rr, double pp, double zz, double &dR, double &dZ) {
                    double BR, Bp, BZ, er, ep, ez, bm, c1, c2, c3, g1, g2, g3;
                    fld.eval_BE(rr, pp, zz, t, BR, Bp, BZ, er, ep, ez, bm, c1, c2, c3, g1, g2, g3, false);
                    double inv = rr / Bp; // note Bp < 0, integrate in -phi so we advance forward
                    dR = -BR * inv; dZ = -BZ * inv;
                };
                double k1r,k1z,k2r,k2z,k3r,k3z,k4r,k4z;
                rhs(R, phi, Z, k1r, k1z);
                rhs(R+0.5*dphi*k1r, phi-0.5*dphi, Z+0.5*dphi*k1z, k2r, k2z);
                rhs(R+0.5*dphi*k2r, phi-0.5*dphi, Z+0.5*dphi*k2z, k3r, k3z);
                rhs(R+dphi*k3r, phi-dphi, Z+dphi*k3z, k4r, k4z);
                double Rn = R + (dphi/6.0)*(k1r + 2*k2r + 2*k3r + k4r);
                double Zn = Z + (dphi/6.0)*(k1z + 2*k2z + 2*k3z + k4z);
                if (!eq.is_inside(Rn, Zn)) { alive = false; break; }
                R = Rn; Z = Zn; phi -= dphi;
            }
            if (!alive) break;
            f << s << "," << std::setprecision(7) << R << "," << Z << "," << turn << "\n";
        }
    }
    std::cout << "[POINCARE] Wrote " << path << "\n";
}

// ---------------------------------------------------------------------------
// Main simulation driver
// ---------------------------------------------------------------------------
int main(int argc, char **argv) {
    Config cfg = parse_args(argc, argv);
    Equilibrium eq;
    if (cfg.device == "iter") {
        if (!eq.load_iter(cfg.eq_path)) return 1;
    } else if (cfg.device == "tftr") {
        eq.init_tftr();
    } else if (cfg.device == "rr_cyl") {
        eq.init_rr_cyl();
    } else {
        std::cerr << "Unknown device: " << cfg.device << "\n"; return 1;
    }

    Field3D fld;
    fld.build(eq, cfg.topo, cfg.dB_rms, cfg.t_TQ, cfg.const_B, cfg.use_E3d,
              cfg.E_phi0, cfg.f_rot, cfg.phase_seed);

    CollisionModel cm;
    cm.t_TQ = cfg.t_TQ; cm.Tf_eV = cfg.Tf_eV; cm.ne_post = cfg.ne_post;
    cm.Z_imp = cfg.Z_imp; cm.m_imp = (cfg.Z_imp > 1.5) ? MNE : MD;
    cm.enable = cfg.collisions;

    if (cfg.test_limits) return run_verification(eq, fld);
    if (cfg.dump_poincare) dump_poincare(eq, fld, cfg.out_prefix + "_poincare.csv");

    AlphaSampler sampler;
    sampler.build(eq, cfg.mono_35, cfg.bulk_thermal);
    double m_part = cfg.test_electron ? ME : MA;
    double q_part = cfg.test_electron ? (-QE) : (2.0 * QE);
    double q_m = q_part / m_part;

    std::cout << "[RUN] device=" << cfg.device << " pusher=" << cfg.pusher
              << " topo=" << cfg.topo << " dB_rms=" << cfg.dB_rms
              << " tTQ=" << cfg.t_TQ*1e3 << "ms tend=" << cfg.t_end*1e3
              << "ms dt=" << cfg.dt << "s N=" << cfg.N_particles
              << " Tf=" << cfg.Tf_eV << "eV ne_post=" << cfg.ne_post
              << " Ephi0=" << cfg.E_phi0 << " frot=" << cfg.f_rot
              << " W_th=" << sampler.W_th_total/1e6 << "MJ P_a=" << sampler.P_alpha_total/1e6
              << "MW W_a=" << sampler.W_alpha_total/1e6 << "MJ"
              << (cfg.bulk_thermal ? " [BULK_THERMAL]" : "") << "\n";

    // Precompute initial conditions deterministically so GC/Boris/ZOW share identical starts!
    std::vector<AlphaInit> inits(cfg.N_particles);
    {
        RNG rng(cfg.seed);
        for (int p = 0; p < cfg.N_particles; ++p) {
            inits[p] = sampler.sample(rng, eq, cfg.mono_35, cfg.bulk_thermal);
            if (cfg.init_rho > 0.0) {
                double th = TWOPI * rng.uni();
                inits[p].R = eq.R_ax + cfg.init_rho * eq.a_min * std::cos(th);
                inits[p].Z = eq.Z_ax + cfg.init_rho * eq.a_min * std::sin(th);
                inits[p].s_pol = cfg.init_rho * cfg.init_rho;
            }
            if (cfg.init_E_keV > 0.0) {
                double E = cfg.init_E_keV * 1e3 * QE;
                double g = 1.0 + E / (m_part * C2);
                inits[p].v = CLIGHT * std::sqrt(std::max(0.0, 1.0 - 1.0 / (g * g)));
            }
        }
    }

    // Multi-resolution 2D wall fluence histograms: (36x18), (72x36), (144x72)
    const int NS[3] = {36, 72, 144};
    const int NP[3] = {18, 36, 72};
    std::vector<double> flu[3], flu_e2[3], bin_area[3];
    std::vector<int> flu_cnt[3];
    for (int r = 0; r < 3; ++r) {
        flu[r].assign(NS[r] * NP[r], 0.0);
        flu_e2[r].assign(NS[r] * NP[r], 0.0);
        flu_cnt[r].assign(NS[r] * NP[r], 0);
        bin_area[r].assign(NS[r], 0.0);
        // Integrate exact 3D area per poloidal arc-length bin
        int nsub = 16;
        for (const auto &seg : eq.wall) {
            for (int q = 0; q < nsub; ++q) {
                double f = (q + 0.5) / nsub;
                double s_loc = seg.s0 + f * seg.ds;
                double R_loc = seg.r0 + f * (seg.r1 - seg.r0);
                int ib = std::min(NS[r] - 1, (int)(s_loc / eq.total_wall_s * NS[r]));
                bin_area[r][ib] += TWOPI * R_loc * (seg.ds / nsub) / NP[r];
            }
        }
    }

    // Time history bins & energy spectrum bins
    const int NT_BIN = 100;
    const int NE_BIN = 36;
    std::vector<double> P_wall_t(NT_BIN, 0.0), N_wall_t(NT_BIN, 0.0), E_loss_spec(NE_BIN, 0.0);
    double E_init_tot = 0.0, E_loss_tot = 0.0, E_coll_tot = 0.0, E_elec_tot = 0.0, E_rem_tot = 0.0, E_therm_tot = 0.0;
    double E_tag[4] = {0,0,0,0}, N_tag[4] = {0,0,0,0};
    double N_loss_tot = 0.0, N_therm_tot = 0.0;
    double sum_r2 = 0.0, sum_r_abs = 0.0, sum_dt_alive = 0.0, sum_inc = 0.0;
    int n_rr_samples = 0;

    // Physical weight per marker [alphas / marker] (or [E_ALPHA0-packets / marker] for bulk_thermal)
    double w_marker = cfg.bulk_thermal
        ? (sampler.W_th_total / (E_ALPHA0 * (double)cfg.N_particles))
        : (sampler.N_alpha_total / (double)cfg.N_particles);
    if (cfg.rr_bench || cfg.test_electron) w_marker = 1.0;

    // Hit log sample (up to 250000 hits)
    struct HitRec { float s_wall, phi, t_ms, E_MeV, R, Z, inc_deg, rho0, E0_MeV; int tag; };
    std::vector<HitRec> hits;
    if (cfg.dump_hits) hits.reserve(std::min(cfg.N_particles, 250000));

    int nsteps = (int)std::llround(cfg.t_end / cfg.dt);
    double dt = cfg.dt;
    int k_coll = (cfg.pusher == "boris") ? 20 : 1; // operator-split collisions every 20 ns for Boris

    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    std::cout << "[OMP] threads=" << nthreads << ", nsteps=" << nsteps << "\n";

    // Per-thread accumulators
    std::vector<std::vector<double>> t_flu[3], t_flu_e2[3];
    std::vector<std::vector<int>> t_flu_cnt[3];
    for (int r = 0; r < 3; ++r) {
        t_flu[r].assign(nthreads, std::vector<double>(NS[r]*NP[r], 0.0));
        t_flu_e2[r].assign(nthreads, std::vector<double>(NS[r]*NP[r], 0.0));
        t_flu_cnt[r].assign(nthreads, std::vector<int>(NS[r]*NP[r], 0));
    }
    std::vector<std::vector<double>> t_Pt(nthreads, std::vector<double>(NT_BIN, 0.0));
    std::vector<std::vector<double>> t_Nt(nthreads, std::vector<double>(NT_BIN, 0.0));
    std::vector<std::vector<double>> t_Es(nthreads, std::vector<double>(NE_BIN, 0.0));
    std::vector<std::vector<HitRec>> t_hits(nthreads);

    #pragma omp parallel reduction(+:E_init_tot,E_loss_tot,E_coll_tot,E_elec_tot,E_rem_tot,E_therm_tot,N_loss_tot,N_therm_tot,sum_r2,sum_r_abs,sum_dt_alive,sum_inc,n_rr_samples)
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double E_tag_l[4] = {0,0,0,0}, N_tag_l[4] = {0,0,0,0};

        #pragma omp for schedule(dynamic, 16)
        for (int p = 0; p < cfg.N_particles; ++p) {
            const auto &in = inits[p];
            RNG prng(cfg.seed + 1000003ULL * (uint64_t)(p + 1));
            double R = in.R, phi = in.phi, Z = in.Z;
            double v0 = in.v, xi = in.xi;
            double gamma0 = 1.0 / std::sqrt(std::max(1e-12, 1.0 - (v0*v0)/C2));
            double E0 = cfg.bulk_thermal ? E_ALPHA0 : ((gamma0 - 1.0) * m_part * C2);
            E_init_tot += E0;

            double BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3;
            fld.eval_BE(R, phi, Z, 0.0, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
            double bR = BR/Bm, bph = Bp/Bm, bZ = BZ/Bm;
            double rho0 = eq.rho_pol(R, Z);

            bool lost = false, therm = false;
            double dE_coll = 0.0, dE_elec = 0.0, E_end = E0;
            double r_start = std::hypot(R - eq.R_ax, Z - eq.Z_ax);

            auto record_hit = [&](double t_hit, double rh, double ph, double zh, int seg_idx,
                                  double E_hit, double vR_h, double vZ_h) {
                lost = true;
                E_end = E_hit;
                const auto &seg = eq.wall[seg_idx];
                double ds_seg = std::hypot(rh - seg.r0, zh - seg.z0);
                double s_hit = std::clamp(seg.s0 + ds_seg, 0.0, eq.total_wall_s - 1e-12);
                double pm = std::fmod(ph, TWOPI); if (pm < 0) pm += TWOPI;
                for (int r = 0; r < 3; ++r) {
                    int ib = std::min(NS[r]-1, (int)(s_hit / eq.total_wall_s * NS[r]));
                    int jb = std::min(NP[r]-1, (int)(pm / TWOPI * NP[r]));
                    int idx_b = ib * NP[r] + jb;
                    t_flu[r][tid][idx_b] += E_hit;
                    t_flu_e2[r][tid][idx_b] += E_hit * E_hit;
                    t_flu_cnt[r][tid][idx_b] += 1;
                }
                int itb = std::min(NT_BIN-1, std::max(0, (int)(t_hit / cfg.t_end * NT_BIN)));
                t_Pt[tid][itb] += E_hit;
                t_Nt[tid][itb] += 1.0;
                int ieb = std::min(NE_BIN-1, std::max(0, (int)(E_hit / E_ALPHA0 * NE_BIN)));
                t_Es[tid][ieb] += E_hit;
                int tg = std::clamp(seg.tag, 0, 3);
                E_tag_l[tg] += E_hit; N_tag_l[tg] += 1.0;
                double vn = std::abs(vR_h * seg.nx + vZ_h * seg.nz);
                double vm = std::max(1e-3, std::hypot(vR_h, vZ_h));
                double inc_deg = std::asin(std::clamp(vn / vm, 0.0, 1.0)) * (180.0 / PI);
                sum_inc += inc_deg;
                N_loss_tot += 1.0;
                if (cfg.dump_hits && (int)t_hits[tid].size() * nthreads < 250000) {
                    t_hits[tid].push_back({(float)s_hit, (float)pm, (float)(t_hit*1e3),
                        (float)(E_hit/(1e6*QE)), (float)rh, (float)zh, (float)inc_deg,
                        (float)rho0, (float)(E0/(1e6*QE)), tg});
                }
            };

            if (cfg.pusher == "gc" || cfg.pusher == "zow") {
                double u0 = gamma0 * v0;
                double upar = u0 * xi;
                double uperp = u0 * std::sqrt(std::max(0.0, 1.0 - xi*xi));
                double mu = 0.5 * m_part * uperp * uperp / Bm;
                GCState st = {R, phi, Z, upar};
                double t = 0.0;
                Field3D::BEFull be_cur;
                if (cfg.pusher == "gc") fld.eval_BE_full(st.R, st.phi, st.Z, 0.0, be_cur);
                for (int step = 0; step < nsteps; ++step) {
                    double R_prev = st.R, Z_prev = st.Z, phi_prev = st.phi;
                    double edv_avg = 0.0;
                    if (cfg.pusher == "gc") {
                        double e1, e2, e3, e4;
                        auto k1 = gc_rhs_from_be(be_cur, st.R, st.upar, mu, q_m, cfg.rel_gc, e1);
                        auto k2 = gc_rhs(fld, {st.R+0.5*dt*k1.R, st.phi+0.5*dt*k1.phi, st.Z+0.5*dt*k1.Z, st.upar+0.5*dt*k1.upar}, mu, t+0.5*dt, q_m, cfg.rel_gc, e2);
                        auto k3 = gc_rhs(fld, {st.R+0.5*dt*k2.R, st.phi+0.5*dt*k2.phi, st.Z+0.5*dt*k2.Z, st.upar+0.5*dt*k2.upar}, mu, t+0.5*dt, q_m, cfg.rel_gc, e3);
                        auto k4 = gc_rhs(fld, {st.R+dt*k3.R, st.phi+dt*k3.phi, st.Z+dt*k3.Z, st.upar+dt*k3.upar}, mu, t+dt, q_m, cfg.rel_gc, e4);
                        st.R    += (dt/6.0)*(k1.R    + 2*k2.R    + 2*k3.R    + k4.R);
                        st.phi  += (dt/6.0)*(k1.phi  + 2*k2.phi  + 2*k3.phi  + k4.phi);
                        st.Z    += (dt/6.0)*(k1.Z    + 2*k2.Z    + 2*k3.Z    + k4.Z);
                        st.upar += (dt/6.0)*(k1.upar + 2*k2.upar + 2*k3.upar + k4.upar);
                        edv_avg = (e1 + 2*e2 + 2*e3 + e4) / 6.0;
                    } else {
                        // Zero-orbit-width: follow field line at fixed speed v_par = v0 * xi (constant E -> exact RR limit!)
                        double vpar_z = v0 * xi;
                        auto zrhs = [&](double rr, double pp, double zz, double tt, double &dR, double &dph, double &dZ) {
                            double br_, bp_, bz_, er_, ep_, ez_, bm_, cc1,cc2,cc3,gg1,gg2,gg3;
                            fld.eval_BE(rr, pp, zz, tt, br_, bp_, bz_, er_, ep_, ez_, bm_, cc1,cc2,cc3,gg1,gg2,gg3, false);
                            double vp_ = vpar_z / bm_;
                            dR = vp_ * br_; dph = vp_ * bp_ / rr; dZ = vp_ * bz_;
                        };
                        double k1r,k1p,k1z,k2r,k2p,k2z,k3r,k3p,k3z,k4r,k4p,k4z;
                        zrhs(st.R, st.phi, st.Z, t, k1r,k1p,k1z);
                        zrhs(st.R+0.5*dt*k1r, st.phi+0.5*dt*k1p, st.Z+0.5*dt*k1z, t+0.5*dt, k2r,k2p,k2z);
                        zrhs(st.R+0.5*dt*k2r, st.phi+0.5*dt*k2p, st.Z+0.5*dt*k2z, t+0.5*dt, k3r,k3p,k3z);
                        zrhs(st.R+dt*k3r, st.phi+dt*k3p, st.Z+dt*k3z, t+dt, k4r,k4p,k4z);
                        st.R   += (dt/6.0)*(k1r + 2*k2r + 2*k3r + k4r);
                        st.phi += (dt/6.0)*(k1p + 2*k2p + 2*k3p + k4p);
                        st.Z   += (dt/6.0)*(k1z + 2*k2z + 2*k3z + k4z);
                    }
                    // Wall hit check
                    double frac, rh, zh; int seg_idx;
                    if (eq.hit_wall(R_prev, Z_prev, st.R, st.Z, frac, seg_idx, rh, zh)) {
                        dE_elec += edv_avg * frac * dt;
                        double E_h;
                        if (cfg.pusher == "zow") {
                            E_h = E_end;
                        } else {
                            fld.eval_BE(rh, phi_prev + frac*(st.phi - phi_prev), zh, t + frac*dt,
                                        BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
                            double gm_h = cfg.rel_gc ? std::sqrt(1.0 + (st.upar*st.upar + 2*mu*Bm/m_part)/C2) : 1.0;
                            E_h = cfg.rel_gc ? (gm_h - 1.0) * m_part * C2 : (0.5*m_part*st.upar*st.upar + mu*Bm);
                        }
                        record_hit(t + frac*dt, rh, phi_prev + frac*(st.phi - phi_prev), zh,
                                   seg_idx, E_h, (st.R - R_prev)/dt, (st.Z - Z_prev)/dt);
                        break;
                    }
                    dE_elec += edv_avg * dt;
                    double t_next = t + dt;

                    // Pre-evaluate BEFull at t_next for GC (reused by collisions AND next step's k1!)
                    double s_p_next = 0.0;
                    if (cfg.pusher == "gc") {
                        fld.eval_BE_full(st.R, st.phi, st.Z, t_next, be_cur);
                        Bm = be_cur.Bmag;
                        s_p_next = be_cur.s_pol;
                    }

                    // Collisions (drag + pitch-angle deflection)
                    if (cm.enable) {
                        if (cfg.pusher == "zow") {
                            fld.eval_BE(st.R, st.phi, st.Z, t_next, BR, Bp, BZ, ER, Ep, EZ, Bm, c1, c2, c3, g1, g2, g3, false);
                            s_p_next = std::pow(eq.rho_pol(st.R, st.Z), 2);
                        }
                        double u2 = (cfg.pusher == "zow") ? 0.0 : (st.upar*st.upar + 2.0*mu*Bm/m_part);
                        if (cfg.pusher == "zow") {
                            double gm_z = 1.0 + E_end / (m_part * C2);
                            u2 = (gm_z*gm_z - 1.0) * C2;
                        }
                        double gm_c = cfg.rel_gc ? std::sqrt(1.0 + u2 / C2) : 1.0;
                        double E_bef = cfg.rel_gc ? (gm_c - 1.0)*m_part*C2 : 0.5*m_part*u2;
                        double v_now = std::sqrt(u2) / gm_c;
                        double nu_v, nu_D, Te_n, ne_n;
                        cm.rates(eq, s_p_next, t_next, v_now, nu_v, nu_D, Te_n, ne_n);
                        double v_th = std::sqrt(3.0 * Te_n * QE / m_part);
                        if (v_now <= 2.0 * v_th && t_next > 0.5 * cfg.t_TQ) {
                            therm = true; E_end = E_bef; N_therm_tot += 1.0; break;
                        }
                        double drag = std::exp(-nu_v * dt);
                        double u_new = std::sqrt(u2) * drag;
                        double xi_now = (cfg.pusher == "zow") ? xi : ((u2 > 0) ? std::clamp(st.upar / std::sqrt(u2), -1.0, 1.0) : 0.0);
                        double dxi = -nu_D * xi_now * dt + std::sqrt(std::max(0.0, nu_D * (1.0 - xi_now*xi_now) * dt)) * prng.gauss();
                        double xi_new = std::clamp(xi_now + dxi, -1.0, 1.0);
                        st.upar = u_new * xi_new;
                        double uperp_new = u_new * std::sqrt(std::max(0.0, 1.0 - xi_new*xi_new));
                        mu = 0.5 * m_part * uperp_new * uperp_new / Bm;
                        double gm_a = cfg.rel_gc ? std::sqrt(1.0 + u_new*u_new / C2) : 1.0;
                        double E_aft = cfg.rel_gc ? (gm_a - 1.0)*m_part*C2 : 0.5*m_part*u_new*u_new;
                        if (cfg.pusher == "zow") { xi = xi_new; v0 = u_new / gm_a; E_end = E_aft; }
                        dE_coll += (E_bef - E_aft);
                    }
                    t = t_next;
                }
                if (!lost && !therm) {
                    if (cfg.pusher != "zow") {
                        Bm = be_cur.Bmag;
                        double u2 = st.upar*st.upar + 2.0*mu*Bm/m_part;
                        double gm_e = cfg.rel_gc ? std::sqrt(1.0 + u2 / C2) : 1.0;
                        E_end = cfg.rel_gc ? (gm_e - 1.0)*m_part*C2 : 0.5*m_part*u2;
                    }
                    double r_end = std::hypot(st.R - eq.R_ax, st.Z - eq.Z_ax);
                    sum_r2 += (r_end - r_start) * (r_end - r_start);
                    sum_r_abs += std::abs(r_end - r_start);
                    sum_dt_alive += cfg.t_end;
                    ++n_rr_samples;
                }
            } else {
                // Full-orbit Relativistic Boris pusher in Cartesian (x, y, z, u = gamma * v)!
                double en = std::max(1e-12, std::hypot(bph, bR));
                // Construct orthonormal basis (b, e1, e2)
                double e1R = -bph / en, e1ph = bR / en, e1Z = 0.0;
                double e2R = bph * e1Z - bZ * e1ph;
                double e2ph = bZ * e1R - bR * e1Z;
                double e2Z = bR * e1ph - bph * e1R;
                double u0 = gamma0 * v0;
                double up0 = u0 * xi, uperp0 = u0 * std::sqrt(std::max(0.0, 1.0 - xi*xi));
                double cg = std::cos(in.gyro), sg = std::sin(in.gyro);
                // Place guiding center at (R, phi, Z), offset particle by rho_L = (v_perp x b)/Omega
                double Omega0 = q_m * Bm;
                double rl = uperp0 / std::abs(Omega0);
                // Exact offset: x = X + (u_perp / Omega) * (-sg e1 + cg e2) matching gyro velocity (cg e1 + sg e2)!
                double sgn_q = (q_m >= 0) ? 1.0 : -1.0;
                double R_p = R + sgn_q * rl * (-sg * e1R + cg * e2R);
                double Z_p = Z + sgn_q * rl * (-sg * e1Z + cg * e2Z);
                double phi_p = phi + sgn_q * rl * (-sg * e1ph + cg * e2ph) / R;
                // Check if initial gyro-offset starts outside wall (prompt first-orbit loss)
                double cp0 = std::cos(phi_p), sp0 = std::sin(phi_p);
                double x = R_p * cp0, y = R_p * sp0, z = Z_p;
                double uR = up0 * bR + uperp0 * (cg * e1R + sg * e2R);
                double uph = up0 * bph + uperp0 * (cg * e1ph + sg * e2ph);
                double uZ = up0 * bZ + uperp0 * (cg * e1Z + sg * e2Z);
                double ux = uR * cp0 - uph * sp0, uy = uR * sp0 + uph * cp0, uz = uZ;

                double t = 0.0;
                double frac0, rh0, zh0; int seg0;
                if (eq.hit_wall(R, Z, R_p, Z_p, frac0, seg0, rh0, zh0)) {
                    record_hit(0.0, rh0, phi_p, zh0, seg0, E0, uR/gamma0, uZ/gamma0);
                } else {
                    for (int step = 0; step < nsteps; ++step) {
                        double R_old = std::hypot(x, y), Z_old = z;
                        double cp = x / R_old, sp = y / R_old;
                        double phi_old = std::atan2(y, x);
                        fld.eval_BE(R_old, phi_old, Z_old, t + 0.5*dt, BR, Bp, BZ, ER, Ep, EZ, Bm, c1,c2,c3,g1,g2,g3, false);
                        double Bx = BR*cp - Bp*sp, By = BR*sp + Bp*cp, Bz_ = BZ;
                        double Ex = ER*cp - Ep*sp, Ey = ER*sp + Ep*cp, Ez_ = EZ;
                        double qm_dt2 = 0.5 * q_m * dt;
                        // Half E acceleration
                        double umx = ux + qm_dt2 * Ex, umy = uy + qm_dt2 * Ey, umz = uz + qm_dt2 * Ez_;
                        double gm_m = std::sqrt(1.0 + (umx*umx + umy*umy + umz*umz) / C2);
                        double tf = qm_dt2 / gm_m;
                        double tx = tf * Bx, ty = tf * By, tz = tf * Bz_;
                        double sf = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
                        double sx = sf * tx, sy = sf * ty, sz = sf * tz;
                        double upx = umx + (umy*tz - umz*ty);
                        double upy = umy + (umz*tx - umx*tz);
                        double upz = umz + (umx*ty - umy*tx);
                        double uppx = umx + (upy*sz - upz*sy);
                        double uppy = umy + (upz*sx - upx*sz);
                        double uppz = umz + (upx*sy - upy*sx);
                        double unx = uppx + qm_dt2 * Ex, uny = uppy + qm_dt2 * Ey, unz = uppz + qm_dt2 * Ez_;
                        double gm_n = std::sqrt(1.0 + (unx*unx + uny*uny + unz*unz) / C2);
                        double gm_avg = 0.5 * (gm_m + gm_n);
                        double dE_step = q_part * ((0.5*(umx+uppx)/gm_avg)*Ex + (0.5*(umy+uppy)/gm_avg)*Ey + (0.5*(umz+uppz)/gm_avg)*Ez_) * dt;
                        ux = unx; uy = uny; uz = unz;
                        double vx = ux / gm_n, vy = uy / gm_n, vz = uz / gm_n;
                        x += vx * dt; y += vy * dt; z += vz * dt;
                        double t_next = t + dt;
                        double R_new = std::hypot(x, y), Z_new = z;
                        double frac, rh, zh; int seg_idx;
                        if (eq.hit_wall(R_old, Z_old, R_new, Z_new, frac, seg_idx, rh, zh)) {
                            dE_elec += dE_step * frac;
                            double E_h = (gm_n - 1.0) * m_part * C2;
                            double phi_h = std::atan2(y, x);
                            double vR_h = vx*(x/R_new) + vy*(y/R_new);
                            record_hit(t + frac*dt, rh, phi_h, zh, seg_idx, E_h, vR_h, vz);
                            break;
                        }
                        dE_elec += dE_step;
                        if (cm.enable && ((step + 1) % k_coll == 0)) {
                            double dtc = dt * k_coll;
                            double u2 = ux*ux + uy*uy + uz*uz;
                            double u_mag = std::sqrt(u2);
                            double gm_c = std::sqrt(1.0 + u2 / C2);
                            double E_bef = (gm_c - 1.0) * m_part * C2;
                            double v_now = u_mag / gm_c;
                            double s_p = std::pow(eq.rho_pol(R_new, Z_new), 2);
                            double nu_v, nu_D, Te_n, ne_n;
                            cm.rates(eq, s_p, t_next, v_now, nu_v, nu_D, Te_n, ne_n);
                            double v_th = std::sqrt(3.0 * Te_n * QE / m_part);
                            if (v_now <= 2.0 * v_th && t_next > 0.5 * cfg.t_TQ) {
                                therm = true; E_end = E_bef; N_therm_tot += 1.0; break;
                            }
                            double drag = std::exp(-nu_v * dtc);
                            double u_new = u_mag * drag;
                            // Exact isotropic 3D pitch-angle scattering on sphere (preserves |u_new|!)
                            if (nu_D * dtc > 0.0) {
                                double sig = std::sqrt(nu_D * dtc);
                                double g1r = prng.gauss(), g2r = prng.gauss();
                                double cx = ux/u_mag, cy = uy/u_mag, cz_ = uz/u_mag;
                                double t1x, t1y, t1z;
                                if (std::abs(cz_) < 0.9) { double n_ = std::hypot(-cy, cx); t1x = -cy/n_; t1y = cx/n_; t1z = 0.0; }
                                else { double n_ = std::hypot(cz_, -cy); t1x = 0.0; t1y = cz_/n_; t1z = -cy/n_; }
                                double t2x = cy*t1z - cz_*t1y, t2y = cz_*t1x - cx*t1z, t2z = cx*t1y - cy*t1x;
                                double nx = cx + sig*(g1r*t1x + g2r*t2x);
                                double ny = cy + sig*(g1r*t1y + g2r*t2y);
                                double nz_ = cz_ + sig*(g1r*t1z + g2r*t2z);
                                double nn = std::sqrt(nx*nx + ny*ny + nz_*nz_);
                                ux = u_new * nx / nn; uy = u_new * ny / nn; uz = u_new * nz_ / nn;
                            } else {
                                ux *= drag; uy *= drag; uz *= drag;
                            }
                            double gm_a = std::sqrt(1.0 + u_new*u_new / C2);
                            dE_coll += (E_bef - (gm_a - 1.0) * m_part * C2);
                        }
                        t = t_next;
                    }
                }
                if (!lost && !therm) {
                    double gm_e = std::sqrt(1.0 + (ux*ux + uy*uy + uz*uz) / C2);
                    E_end = (gm_e - 1.0) * m_part * C2;
                    double r_end = std::hypot(std::hypot(x, y) - eq.R_ax, z - eq.Z_ax);
                    sum_r2 += (r_end - r_start) * (r_end - r_start);
                    sum_r_abs += std::abs(r_end - r_start);
                    sum_dt_alive += cfg.t_end;
                    ++n_rr_samples;
                }
            }

            E_coll_tot += dE_coll;
            E_elec_tot += dE_elec;
            if (lost) E_loss_tot += E_end;
            else if (therm) E_therm_tot += E_end;
            else E_rem_tot += E_end;
        }

        #pragma omp critical
        {
            for (int t = 0; t < 4; ++t) { E_tag[t] += E_tag_l[t]; N_tag[t] += N_tag_l[t]; }
        }
    }

    // Merge thread histograms
    for (int tid = 0; tid < nthreads; ++tid) {
        for (int r = 0; r < 3; ++r)
            for (size_t k = 0; k < flu[r].size(); ++k) {
                flu[r][k]     += t_flu[r][tid][k];
                flu_e2[r][k]  += t_flu_e2[r][tid][k];
                flu_cnt[r][k] += t_flu_cnt[r][tid][k];
            }
        for (int k = 0; k < NT_BIN; ++k) { P_wall_t[k] += t_Pt[tid][k]; N_wall_t[k] += t_Nt[tid][k]; }
        for (int k = 0; k < NE_BIN; ++k) E_loss_spec[k] += t_Es[tid][k];
        if (cfg.dump_hits) hits.insert(hits.end(), t_hits[tid].begin(), t_hits[tid].end());
    }

    double fE_loss  = E_loss_tot  / E_init_tot;
    double fE_coll  = E_coll_tot  / E_init_tot;
    double fE_rem   = E_rem_tot   / E_init_tot;
    double fE_therm = E_therm_tot / E_init_tot;
    double fE_elec  = E_elec_tot  / E_init_tot;
    double fE_bal   = (E_loss_tot + E_coll_tot + E_rem_tot + E_therm_tot - E_init_tot - E_elec_tot) / E_init_tot;
    double fN_loss  = N_loss_tot / cfg.N_particles;

    double D_eff = (n_rr_samples > 0) ? (sum_r2 / (2.0 * sum_dt_alive)) : 0.0;
    double W_loss_MJ = E_loss_tot * w_marker / 1e6;
    double W_init_MJ = E_init_tot * w_marker / 1e6;
    double A_grand = eq.area_by_tag[0] + eq.area_by_tag[1] + eq.area_by_tag[2] + eq.area_by_tag[3];
    double A_fw = eq.area_by_tag[0] + eq.area_by_tag[1] + eq.area_by_tag[2];
    double mean_inc = (N_loss_tot > 0) ? (sum_inc / N_loss_tot) : 0.0;

    // Peak local wall energy density [MJ/m^2], peak bin counts, exact MC SE, and peaking factor at 3 bin resolutions!
    double u_peak_MJ[3] = {0,0,0}, u_peak_se[3] = {0,0,0}, peak_area[3] = {0,0,0};
    int peak_cnt[3] = {0,0,0}, peak_ib[3] = {-1,-1,-1}, peak_jb[3] = {-1,-1,-1};
    double PF_all[3] = {0,0,0}, PF_fw[3] = {0,0,0}, u_peak_fw[3] = {0,0,0};
    double u_mean_all = W_loss_MJ / std::max(1.0, A_grand);
    for (int r = 0; r < 3; ++r) {
        double pmax = 0.0, pfmax = 0.0;
        for (int ib = 0; ib < NS[r]; ++ib) {
            double s_mid = (ib + 0.5) / NS[r] * eq.total_wall_s;
            int tg = 0;
            for (const auto &seg : eq.wall) if (s_mid >= seg.s0 && s_mid <= seg.s0 + seg.ds) { tg = seg.tag; break; }
            for (int jb = 0; jb < NP[r]; ++jb) {
                int idx_b = ib * NP[r] + jb;
                double u = flu[r][idx_b] * w_marker / (1e6 * bin_area[r][ib]);
                if (u > pmax) {
                    pmax = u;
                    peak_cnt[r] = flu_cnt[r][idx_b];
                    peak_area[r] = bin_area[r][ib];
                    peak_ib[r] = ib; peak_jb[r] = jb;
                    u_peak_se[r] = std::sqrt(flu_e2[r][idx_b]) * w_marker / (1e6 * bin_area[r][ib]);
                }
                if (tg != 3 && u > pfmax) pfmax = u;
            }
        }
        u_peak_MJ[r] = pmax;
        u_peak_fw[r] = pfmax;
        PF_all[r] = (u_mean_all > 1e-12) ? (pmax / u_mean_all) : 0.0;
        double W_fw = (E_tag[0]+E_tag[1]+E_tag[2]) * w_marker / 1e6;
        double u_mean_fw = W_fw / std::max(1.0, A_fw);
        PF_fw[r] = (u_mean_fw > 1e-12) ? (pfmax / u_mean_fw) : 0.0;
    }

    // Write summary JSON
    std::ofstream js(cfg.out_prefix + "_summary.json");
    js << std::setprecision(10);
    js << "{\n"
       << "  \"device\": \"" << cfg.device << "\", \"pusher\": \"" << cfg.pusher << "\", \"topo\": \"" << cfg.topo << "\",\n"
       << "  \"dB_rms\": " << cfg.dB_rms << ", \"t_TQ_s\": " << cfg.t_TQ << ", \"t_end_s\": " << cfg.t_end << ", \"dt_s\": " << cfg.dt << ",\n"
       << "  \"N_particles\": " << cfg.N_particles << ", \"seed\": " << cfg.seed << ", \"phase_seed\": " << cfg.phase_seed << ",\n"
       << "  \"Tf_eV\": " << cfg.Tf_eV << ", \"ne_post\": " << cfg.ne_post << ", \"Z_imp\": " << cfg.Z_imp << ",\n"
       << "  \"E_phi0_Vm\": " << cfg.E_phi0 << ", \"f_rot_Hz\": " << cfg.f_rot << ",\n"
       << "  \"const_B\": " << (cfg.const_B?"true":"false") << ", \"use_E3d\": " << (cfg.use_E3d?"true":"false")
       << ", \"collisions\": " << (cfg.collisions?"true":"false") << ", \"mono_35\": " << (cfg.mono_35?"true":"false")
       << ", \"bulk_thermal\": " << (cfg.bulk_thermal?"true":"false") << ",\n"
       << "  \"W_th_MJ\": " << sampler.W_th_total/1e6 << ", \"P_alpha_MW\": " << sampler.P_alpha_total/1e6 << ",\n"
       << "  \"W_alpha_inventory_MJ\": " << sampler.W_alpha_total/1e6 << ", \"W_init_run_MJ\": " << W_init_MJ << ", \"W_loss_MJ\": " << W_loss_MJ << ",\n"
       << "  \"fE_loss\": " << fE_loss << ", \"fN_loss\": " << fN_loss << ", \"fE_coll\": " << fE_coll
       << ", \"fE_rem\": " << fE_rem << ", \"fE_therm\": " << fE_therm << ", \"fE_elec\": " << fE_elec
       << ", \"fE_balance_err\": " << fE_bal << ",\n"
       << "  \"fE_regions\": {\"OUTBOARD_FW\": " << E_tag[0]/E_init_tot << ", \"TOP_FW\": " << E_tag[1]/E_init_tot
       << ", \"INBOARD_FW\": " << E_tag[2]/E_init_tot << ", \"DIVERTOR\": " << E_tag[3]/E_init_tot << "},\n"
       << "  \"fN_regions\": {\"OUTBOARD_FW\": " << N_tag[0]/cfg.N_particles << ", \"TOP_FW\": " << N_tag[1]/cfg.N_particles
       << ", \"INBOARD_FW\": " << N_tag[2]/cfg.N_particles << ", \"DIVERTOR\": " << N_tag[3]/cfg.N_particles << "},\n"
       << "  \"D_eff_m2s\": " << D_eff << ", \"mean_inc_deg\": " << mean_inc << ",\n"
       << "  \"u_mean_all_MJm2\": " << u_mean_all << ",\n"
       << "  \"u_peak_MJm2_36x18\": " << u_peak_MJ[0] << ", \"u_peak_MJm2_72x36\": " << u_peak_MJ[1] << ", \"u_peak_MJm2_144x72\": " << u_peak_MJ[2] << ",\n"
       << "  \"u_peak_se_MJm2_36x18\": " << u_peak_se[0] << ", \"u_peak_se_MJm2_72x36\": " << u_peak_se[1] << ", \"u_peak_se_MJm2_144x72\": " << u_peak_se[2] << ",\n"
       << "  \"peak_count_36x18\": " << peak_cnt[0] << ", \"peak_count_72x36\": " << peak_cnt[1] << ", \"peak_count_144x72\": " << peak_cnt[2] << ",\n"
       << "  \"peak_area_m2_36x18\": " << peak_area[0] << ", \"peak_area_m2_72x36\": " << peak_area[1] << ", \"peak_area_m2_144x72\": " << peak_area[2] << ",\n"
       << "  \"peak_ij_36x18\": [" << peak_ib[0] << "," << peak_jb[0] << "], \"peak_ij_72x36\": [" << peak_ib[1] << "," << peak_jb[1] << "], \"peak_ij_144x72\": [" << peak_ib[2] << "," << peak_jb[2] << "],\n"
       << "  \"u_peak_fw_MJm2_72x36\": " << u_peak_fw[1] << ",\n"
       << "  \"PF_all_36x18\": " << PF_all[0] << ", \"PF_all_72x36\": " << PF_all[1] << ", \"PF_all_144x72\": " << PF_all[2] << ",\n"
       << "  \"PF_fw_36x18\": " << PF_fw[0] << ", \"PF_fw_72x36\": " << PF_fw[1] << ", \"PF_fw_144x72\": " << PF_fw[2] << ",\n"
       << "  \"P_wall_MW_t\": [";
    double dt_tb = cfg.t_end / NT_BIN;
    for (int k = 0; k < NT_BIN; ++k) js << (k?",":"") << (P_wall_t[k] * w_marker / (1e6 * dt_tb));
    js << "],\n  \"fE_loss_cum_t\": [";
    double cum = 0.0;
    for (int k = 0; k < NT_BIN; ++k) { cum += P_wall_t[k] / E_init_tot; js << (k?",":"") << cum; }
    js << "],\n  \"E_loss_spec_frac\": [";
    for (int k = 0; k < NE_BIN; ++k) js << (k?",":"") << (E_loss_spec[k] / E_init_tot);
    js << "]\n}\n";

    // Write compact 2D wall fluence CSV at 72x36 (and 36x18) if dump_hits requested
    if (cfg.dump_hits) {
        std::ofstream fc(cfg.out_prefix + "_fluence_72x36.csv");
        fc << "ib,jb,s_mid_m,phi_mid_rad,area_m2,u_MJm2,count,u_se_MJm2\n";
        for (int ib = 0; ib < NS[1]; ++ib) {
            double s_m = (ib + 0.5) / NS[1] * eq.total_wall_s;
            for (int jb = 0; jb < NP[1]; ++jb) {
                int idx_b = ib * NP[1] + jb;
                double u = flu[1][idx_b] * w_marker / (1e6 * bin_area[1][ib]);
                if (u > 0.0) {
                    double use = std::sqrt(flu_e2[1][idx_b]) * w_marker / (1e6 * bin_area[1][ib]);
                    fc << ib << "," << jb << "," << s_m << "," << ((jb + 0.5) / NP[1] * TWOPI) << ","
                       << bin_area[1][ib] << "," << u << "," << flu_cnt[1][idx_b] << "," << use << "\n";
                }
            }
        }
        std::ofstream fc36(cfg.out_prefix + "_fluence_36x18.csv");
        fc36 << "ib,jb,s_mid_m,phi_mid_rad,area_m2,u_MJm2,count,u_se_MJm2\n";
        for (int ib = 0; ib < NS[0]; ++ib) {
            double s_m = (ib + 0.5) / NS[0] * eq.total_wall_s;
            for (int jb = 0; jb < NP[0]; ++jb) {
                int idx_b = ib * NP[0] + jb;
                double u = flu[0][idx_b] * w_marker / (1e6 * bin_area[0][ib]);
                if (u > 0.0) {
                    double use = std::sqrt(flu_e2[0][idx_b]) * w_marker / (1e6 * bin_area[0][ib]);
                    fc36 << ib << "," << jb << "," << s_m << "," << ((jb + 0.5) / NP[0] * TWOPI) << ","
                         << bin_area[0][ib] << "," << u << "," << flu_cnt[0][idx_b] << "," << use << "\n";
                }
            }
        }
        std::ofstream fh(cfg.out_prefix + "_hits.csv");
        fh << "s_wall,phi,t_ms,E_MeV,R,Z,inc_deg,rho0,E0_MeV,tag\n";
        for (const auto &h : hits) {
            fh << h.s_wall << "," << h.phi << "," << h.t_ms << "," << h.E_MeV << ","
               << h.R << "," << h.Z << "," << h.inc_deg << "," << h.rho0 << "," << h.E0_MeV << "," << h.tag << "\n";
        }
    }

    std::cout << std::fixed << std::setprecision(4)
              << "[OUT] fE_loss=" << fE_loss*100 << "% (W_loss=" << W_loss_MJ << " MJ) "
              << "fN_loss=" << fN_loss*100 << "% fE_coll=" << fE_coll*100 << "% "
              << "fE_elec=" << fE_elec*100 << "% fE_rem=" << fE_rem*100 << "% "
              << "bal=" << std::scientific << std::setprecision(2) << fE_bal << std::fixed << std::setprecision(4)
              << " | OUT=" << E_tag[0]/E_init_tot*100 << "% TOP=" << E_tag[1]/E_init_tot*100
              << "% IN=" << E_tag[2]/E_init_tot*100 << "% DIV=" << E_tag[3]/E_init_tot*100 << "%\n"
              << "      u_peak[36x18]=" << u_peak_MJ[0] << "+-" << u_peak_se[0] << " (k=" << peak_cnt[0] << ", A=" << peak_area[0] << " m2)"
              << " u_peak[72x36]=" << u_peak_MJ[1] << "+-" << u_peak_se[1] << " (k=" << peak_cnt[1] << ", A=" << peak_area[1] << " m2)"
              << " u_peak[144x72]=" << u_peak_MJ[2] << "+-" << u_peak_se[2] << " (k=" << peak_cnt[2] << ")\n"
              << "      PF_all[72x36]=" << PF_all[1] << " D_eff=" << D_eff << " m2/s inc=" << mean_inc << " deg\n";
    return 0;
}
