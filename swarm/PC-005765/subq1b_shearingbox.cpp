// 2D axisymmetric (x, z) stratified / unstratified non-ideal shearing-box MHD solver.
// Features:
// - Locally isothermal EOS (P = rho * cs^2, cs = 1, Omega = 1, q = 1.5)
// - Constrained Transport (CT) keeping div(B) = 0 to machine precision
// - LLF (Rusanov) conservative finite-volume fluxes with van Leer slope limiter (2nd order)
// - Non-ideal MHD (Ohmic, Hall with arbitrary sign, Ambipolar diffusion) with
//   explicit RK2 + subcycling for Hall/AD/Ohmic (exact RKL1/RK2 adaptive substeps)
// - Verification modes: diff_test, whistler_test, num_eta_test, mri_lin_test, box
//
// Build: g++ -O3 -std=c++17 -fopenmp -o subq1b_shearingbox subq1b_shearingbox.cpp -lm
// Run:   OMP_NUM_THREADS=2 ./subq1b_shearingbox <mode> [args...]

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Params {
    int nx = 64, nz = 128;
    double Lx = 2.0, Lz = 4.0;
    double t_end = 10.0;
    double cfl = 0.35;
    double q = 1.5;
    double omega = 1.0;
    double cs = 1.0;
    double b0 = 0.1;      // initial vertical field B_z0 (signed!)
    double eta_O = 0.0;
    double eta_H = 0.0;   // signed: eta_H_phys * sgn(B_z0) -> wait: E_H = eta_H (J x e_B), so polarity via b0 sign!
    double eta_AD = 0.0;
    int stratified = 0;   // 0=periodic z (g_z=0), 1=stratified (g_z=-Omega^2 z, outflow z)
    double z_max = 3.0;
    double pert_amp = 1e-4;
    int mode_k = 1;       // for linear tests
    std::string out_prefix = "sb_out";
};

inline double minmod(double a, double b) {
    return (a * b > 0.0) ? ((std::fabs(a) < std::fabs(b)) ? a : b) : 0.0;
}

inline double vanleer(double dm, double dp) {
    double p = dm * dp;
    return (p > 0.0) ? (2.0 * p / (dm + dp)) : 0.0;
}

struct Grid {
    int nx, nz, ng = 2;
    int sx, sz; // padded sizes
    double dx, dz, xmin, zmin;
    // Cell-centered conserved: rho, mx, my, mz, By
    // Face-centered magnetic: Bx on x-faces (i=0..nx), Bz on z-faces (k=0..nz)
    // Stored in padded arrays [sx * sz] for simplicity (Bx at left x-face of cell i, Bz at bottom z-face of cell k)
    std::vector<double> rho, mx, my, mz, by, bx, bz;
    Params P;

    explicit Grid(const Params& p) : nx(p.nx), nz(p.nz), P(p) {
        sx = nx + 2 * ng;
        sz = nz + 2 * ng;
        dx = P.Lx / nx;
        dz = P.Lz / nz;
        xmin = -0.5 * P.Lx;
        zmin = -0.5 * P.Lz;
        size_t n = (size_t)sx * sz;
        rho.assign(n, 1.0);
        mx.assign(n, 0.0);
        my.assign(n, 0.0);
        mz.assign(n, 0.0);
        by.assign(n, 0.0);
        bx.assign(n, 0.0);
        bz.assign(n, P.b0);
    }
    inline int idx(int i, int k) const { return i * sz + k; }
    inline double xc(int i) const { return xmin + (i - ng + 0.5) * dx; }
    inline double zc(int k) const { return zmin + (k - ng + 0.5) * dz; }
    inline double zf(int k) const { return zmin + (k - ng) * dz; }
    inline double bx_cc(int i, int k) const { return 0.5 * (bx[idx(i, k)] + bx[idx(i + 1, k)]); }
    inline double bz_cc(int i, int k) const { return 0.5 * (bz[idx(i, k)] + bz[idx(i, k + 1)]); }
};

void apply_bc(Grid& G) {
    int ng = G.ng, nx = G.nx, nz = G.nz;
    // Periodic in x (all variables, exact for 2D axisymmetric shearing box)
    for (int g = 0; g < ng; ++g) {
        for (int k = 0; k < G.sz; ++k) {
            int il = ng - 1 - g, sl = ng + nx - 1 - g;
            int ir = ng + nx + g, sr = ng + g;
            G.rho[G.idx(il, k)] = G.rho[G.idx(sl, k)];
            G.mx[G.idx(il, k)]  = G.mx[G.idx(sl, k)];
            G.my[G.idx(il, k)]  = G.my[G.idx(sl, k)];
            G.mz[G.idx(il, k)]  = G.mz[G.idx(sl, k)];
            G.by[G.idx(il, k)]  = G.by[G.idx(sl, k)];
            G.bx[G.idx(il, k)]  = G.bx[G.idx(sl, k)];
            G.bz[G.idx(il, k)]  = G.bz[G.idx(sl, k)];

            G.rho[G.idx(ir, k)] = G.rho[G.idx(sr, k)];
            G.mx[G.idx(ir, k)]  = G.mx[G.idx(sr, k)];
            G.my[G.idx(ir, k)]  = G.my[G.idx(sr, k)];
            G.mz[G.idx(ir, k)]  = G.mz[G.idx(sr, k)];
            G.by[G.idx(ir, k)]  = G.by[G.idx(sr, k)];
            G.bx[G.idx(ir, k)]  = G.bx[G.idx(sr, k)];
            G.bz[G.idx(ir, k)]  = G.bz[G.idx(sr, k)];
        }
    }
    if (!G.P.stratified) {
        // Periodic in z
        for (int i = 0; i < G.sx; ++i) {
            for (int g = 0; g < ng; ++g) {
                int kb = ng - 1 - g, sb = ng + nz - 1 - g;
                int kt = ng + nz + g, st = ng + g;
                G.rho[G.idx(i, kb)] = G.rho[G.idx(i, sb)];
                G.mx[G.idx(i, kb)]  = G.mx[G.idx(i, sb)];
                G.my[G.idx(i, kb)]  = G.my[G.idx(i, sb)];
                G.mz[G.idx(i, kb)]  = G.mz[G.idx(i, sb)];
                G.by[G.idx(i, kb)]  = G.by[G.idx(i, sb)];
                G.bx[G.idx(i, kb)]  = G.bx[G.idx(i, sb)];
                G.bz[G.idx(i, kb)]  = G.bz[G.idx(i, sb)];

                G.rho[G.idx(i, kt)] = G.rho[G.idx(i, st)];
                G.mx[G.idx(i, kt)]  = G.mx[G.idx(i, st)];
                G.my[G.idx(i, kt)]  = G.my[G.idx(i, st)];
                G.mz[G.idx(i, kt)]  = G.mz[G.idx(i, st)];
                G.by[G.idx(i, kt)]  = G.by[G.idx(i, st)];
                G.bx[G.idx(i, kt)]  = G.bx[G.idx(i, st)];
                G.bz[G.idx(i, kt)]  = G.bz[G.idx(i, st)];
            }
        }
    } else {
        // Stratified hydrostatic-extrapolated outflow + diode vz + vertical Bz
        for (int i = 0; i < G.sx; ++i) {
            int k0 = ng, k1 = ng + nz - 1;
            double z0 = G.zc(k0), z1 = G.zc(k1);
            for (int g = 1; g <= ng; ++g) {
                int kb = k0 - g, kt = k1 + g;
                double fac_b = std::exp(-0.5 * (G.zc(kb)*G.zc(kb) - z0*z0) * G.P.omega*G.P.omega / (G.P.cs*G.P.cs));
                double fac_t = std::exp(-0.5 * (G.zc(kt)*G.zc(kt) - z1*z1) * G.P.omega*G.P.omega / (G.P.cs*G.P.cs));
                double rb = std::max(1e-3, G.rho[G.idx(i, k0)] * std::min(1.0, fac_b));
                double rt = std::max(1e-3, G.rho[G.idx(i, k1)] * std::min(1.0, fac_t));
                double r0 = std::max(1e-3, G.rho[G.idx(i, k0)]);
                double r1 = std::max(1e-3, G.rho[G.idx(i, k1)]);
                G.rho[G.idx(i, kb)] = rb;
                G.mx[G.idx(i, kb)]  = rb * (G.mx[G.idx(i, k0)] / r0);
                G.my[G.idx(i, kb)]  = rb * (G.my[G.idx(i, k0)] / r0);
                G.mz[G.idx(i, kb)]  = rb * std::min(0.0, G.mz[G.idx(i, k0)] / r0);
                G.by[G.idx(i, kb)]  = 0.0;
                G.bx[G.idx(i, kb)]  = 0.0;
                G.bz[G.idx(i, kb)]  = G.P.b0;

                G.rho[G.idx(i, kt)] = rt;
                G.mx[G.idx(i, kt)]  = rt * (G.mx[G.idx(i, k1)] / r1);
                G.my[G.idx(i, kt)]  = rt * (G.my[G.idx(i, k1)] / r1);
                G.mz[G.idx(i, kt)]  = rt * std::max(0.0, G.mz[G.idx(i, k1)] / r1);
                G.by[G.idx(i, kt)]  = 0.0;
                G.bx[G.idx(i, kt)]  = 0.0;
                G.bz[G.idx(i, kt)]  = G.bz[G.idx(i, k1 + 1)];
            }
            // Do NOT overwrite active-boundary faces G.bz[k0]/G.bz[k1+1] — CT keeps div(B)=0 to machine precision!
        }
    }
}

struct Flux5 { double fr, fmx, fmy, fmz, fby; };

inline Flux5 flux_x(double r, double vx, double vy, double vz, double bx, double by, double bz, double cs2) {
    double ptot = r * cs2 + 0.5 * (bx*bx + by*by + bz*bz);
    return {r*vx, r*vx*vx + ptot - bx*bx, r*vx*vy - bx*by, r*vx*vz - bx*bz, vx*by - vy*bx};
}
inline Flux5 flux_z(double r, double vx, double vy, double vz, double bx, double by, double bz, double cs2) {
    double ptot = r * cs2 + 0.5 * (bx*bx + by*by + bz*bz);
    return {r*vz, r*vz*vx - bz*bx, r*vz*vy - bz*by, r*vz*vz + ptot - bz*bz, vz*by - vy*bz};
}

inline double fast_speed(double r, double bn2, double bt2, double cs2) {
    double va2 = (bn2 + bt2) / r;
    double van2 = bn2 / r;
    double disc = std::max(0.0, (cs2 + va2)*(cs2 + va2) - 4.0*cs2*van2);
    return std::sqrt(0.5 * (cs2 + va2 + std::sqrt(disc)));
}

// One ideal-MHD RHS evaluation (hydro + shearing source + ideal CT EMF Ey)
void ideal_rhs(Grid& G, double& dt_out,
               std::vector<double>& drho, std::vector<double>& dmx,
               std::vector<double>& dmy,  std::vector<double>& dmz,
               std::vector<double>& dby,  std::vector<double>& dbx,
               std::vector<double>& dbz,  bool compute_dt) {
    apply_bc(G);
    int ng = G.ng, nx = G.nx, nz = G.nz;
    size_t N = (size_t)G.sx * G.sz;
    drho.assign(N, 0.0); dmx.assign(N, 0.0); dmy.assign(N, 0.0); dmz.assign(N, 0.0);
    dby.assign(N, 0.0);  dbx.assign(N, 0.0); dbz.assign(N, 0.0);
    double cs2 = G.P.cs * G.P.cs;

    // Store ideal Ey at corners (i, k) corresponding to left-x, bottom-z corner of cell (i,k)
    // and fluxes on x-faces (i,k) and z-faces (i,k)
    std::vector<double> ey(N, 0.0);
    std::vector<Flux5> Fx(N, {0,0,0,0,0}), Fz(N, {0,0,0,0,0});

    double max_sx = 1e-12, max_sz = 1e-12;

    // X-face fluxes (i = ng .. ng+nx, k = ng .. ng+nz-1)
    #pragma omp parallel for reduction(max:max_sx)
    for (int i = ng; i <= ng + nx; ++i) {
        for (int k = ng; k < ng + nz; ++k) {
            int im1 = G.idx(i - 1, k), ic = G.idx(i, k);
            int im2 = G.idx(i - 2, k), ip1 = G.idx(i + 1, k);
            auto prim = [&](int id, double& r, double& vx, double& vy, double& vz, double& by, double& bz) {
                r = std::max(1e-3, G.rho[id]);
                vx = G.mx[id]/r; vy = G.my[id]/r; vz = G.mz[id]/r;
                by = G.by[id];
                bz = 0.5*(G.bz[id] + G.bz[id + 1]);
            };
            double rl, vxl, vyl, vzl, byl, bzl;
            double rr, vxr, vyr, vzr, byr, bzr;
            double rm, vxm, vym, vzm, bym, bzm;
            double rp, vxp, vyp, vzp, byp, bzp;
            prim(im2, rm, vxm, vym, vzm, bym, bzm);
            prim(im1, rl, vxl, vyl, vzl, byl, bzl);
            prim(ic,  rr, vxr, vyr, vzr, byr, bzr);
            prim(ip1, rp, vxp, vyp, vzp, byp, bzp);

            double rL = rl + 0.5*vanleer(rl-rm, rr-rl);
            double rR = rr - 0.5*vanleer(rr-rl, rp-rr);
            double vxL = vxl + 0.5*vanleer(vxl-vxm, vxr-vxl);
            double vxR = vxr - 0.5*vanleer(vxr-vxl, vxp-vxr);
            double vyL = vyl + 0.5*vanleer(vyl-vym, vyr-vyl);
            double vyR = vyr - 0.5*vanleer(vyr-vyl, vyp-vyr);
            double vzL = vzl + 0.5*vanleer(vzl-vzm, vzr-vzl);
            double vzR = vzr - 0.5*vanleer(vzr-vzl, vzp-vzr);
            double byL = byl + 0.5*vanleer(byl-bym, byr-byl);
            double byR = byr - 0.5*vanleer(byr-byl, byp-byr);
            double bzL = bzl + 0.5*vanleer(bzl-bzm, bzr-bzl);
            double bzR = bzr - 0.5*vanleer(bzr-bzl, bzp-bzr);
            rL = std::max(1e-3, rL); rR = std::max(1e-3, rR);

            double bxf = G.bx[ic];
            double sl = fast_speed(rL, bxf*bxf, byL*byL + bzL*bzL, cs2);
            double sr = fast_speed(rR, bxf*bxf, byR*byR + bzR*bzR, cs2);
            double smax = std::max(std::fabs(vxL) + sl, std::fabs(vxR) + sr);
            if (smax > max_sx) max_sx = smax;

            Flux5 fl = flux_x(rL, vxL, vyL, vzL, bxf, byL, bzL, cs2);
            Flux5 fr = flux_x(rR, vxR, vyR, vzR, bxf, byR, bzR, cs2);
            Fx[ic] = {
                0.5*(fl.fr + fr.fr)   - 0.5*smax*(rR - rL),
                0.5*(fl.fmx + fr.fmx) - 0.5*smax*(rR*vxR - rL*vxL),
                0.5*(fl.fmy + fr.fmy) - 0.5*smax*(rR*vyR - rL*vyL),
                0.5*(fl.fmz + fr.fmz) - 0.5*smax*(rR*vzR - rL*vzL),
                0.5*(fl.fby + fr.fby) - 0.5*smax*(byR - byL),
            };
        }
    }

    // Z-face fluxes (i = ng .. ng+nx-1, k = ng .. ng+nz)
    #pragma omp parallel for reduction(max:max_sz)
    for (int i = ng; i < ng + nx; ++i) {
        for (int k = ng; k <= ng + nz; ++k) {
            int km2 = G.idx(i, k - 2), km1 = G.idx(i, k - 1), ic = G.idx(i, k), kp1 = G.idx(i, k + 1);
            auto prim = [&](int id, double& r, double& vx, double& vy, double& vz, double& bx, double& by) {
                r = std::max(1e-3, G.rho[id]);
                vx = G.mx[id]/r; vy = G.my[id]/r; vz = G.mz[id]/r;
                by = G.by[id];
                bx = 0.5*(G.bx[id] + G.bx[id + G.sz]);
            };
            double rm, vxm, vym, vzm, bxm, bym;
            double rl, vxl, vyl, vzl, bxl, byl;
            double rr, vxr, vyr, vzr, bxr, byr;
            double rp, vxp, vyp, vzp, bxp, byp;
            prim(km2, rm, vxm, vym, vzm, bxm, bym);
            prim(km1, rl, vxl, vyl, vzl, bxl, byl);
            prim(ic,  rr, vxr, vyr, vzr, bxr, byr);
            prim(kp1, rp, vxp, vyp, vzp, bxp, byp);

            double rL = std::max(1e-3, rl + 0.5*vanleer(rl-rm, rr-rl));
            double rR = std::max(1e-3, rr - 0.5*vanleer(rr-rl, rp-rr));
            double vxL = vxl + 0.5*vanleer(vxl-vxm, vxr-vxl);
            double vxR = vxr - 0.5*vanleer(vxr-vxl, vxp-vxr);
            double vyL = vyl + 0.5*vanleer(vyl-vym, vyr-vyl);
            double vyR = vyr - 0.5*vanleer(vyr-vyl, vyp-vyr);
            double vzL = vzl + 0.5*vanleer(vzl-vzm, vzr-vzl);
            double vzR = vzr - 0.5*vanleer(vzr-vzl, vzp-vzr);
            double bxL = bxl + 0.5*vanleer(bxl-bxm, bxr-bxl);
            double bxR = bxr - 0.5*vanleer(bxr-bxl, bxp-bxr);
            double byL = byl + 0.5*vanleer(byl-bym, byr-byl);
            double byR = byr - 0.5*vanleer(byr-byl, byp-byr);

            double bzf = G.bz[ic];
            double sl = fast_speed(rL, bzf*bzf, bxL*bxL + byL*byL, cs2);
            double sr = fast_speed(rR, bzf*bzf, bxR*bxR + byR*byR, cs2);
            double smax = std::max(std::fabs(vzL) + sl, std::fabs(vzR) + sr);
            if (smax > max_sz) max_sz = smax;

            Flux5 fl = flux_z(rL, vxL, vyL, vzL, bxL, byL, bzf, cs2);
            Flux5 fr = flux_z(rR, vxR, vyR, vzR, bxR, byR, bzf, cs2);
            Fz[ic] = {
                0.5*(fl.fr + fr.fr)   - 0.5*smax*(rR - rL),
                0.5*(fl.fmx + fr.fmx) - 0.5*smax*(rR*vxR - rL*vxL),
                0.5*(fl.fmy + fr.fmy) - 0.5*smax*(rR*vyR - rL*vyL),
                0.5*(fl.fmz + fr.fmz) - 0.5*smax*(rR*vzR - rL*vzL),
                0.5*(fl.fby + fr.fby) - 0.5*smax*(byR - byL),
            };
        }
    }

    // Ideal corner Ey = -(v x B)_y = vx*Bz - vz*Bx (simple central average + LLF dissipation in Bx, Bz!)
    #pragma omp parallel for
    for (int i = ng; i <= ng + nx; ++i) {
        for (int k = ng; k <= ng + nz; ++k) {
            int c00 = G.idx(i - 1, k - 1), c10 = G.idx(i, k - 1);
            int c01 = G.idx(i - 1, k),     c11 = G.idx(i, k);
            double vx = 0.25*(G.mx[c00]/G.rho[c00] + G.mx[c10]/G.rho[c10] + G.mx[c01]/G.rho[c01] + G.mx[c11]/G.rho[c11]);
            double vz = 0.25*(G.mz[c00]/G.rho[c00] + G.mz[c10]/G.rho[c10] + G.mz[c01]/G.rho[c01] + G.mz[c11]/G.rho[c11]);
            double bxm = 0.5*(G.bx[c10] + G.bx[c11]);
            double bzm = 0.5*(G.bz[c01] + G.bz[c11]);
            double rm = 0.25*(G.rho[c00] + G.rho[c10] + G.rho[c01] + G.rho[c11]);
            double va = std::sqrt((bxm*bxm + bzm*bzm)/std::max(rm,1e-5)) + std::fabs(vx) + std::fabs(vz);
            // Small upwind stabilizing dissipation for Bx, Bz:
            // dBx/dt = +dEy/dz, so Ey needs +0.5*va*(Bx_top - Bx_bot)
            // dBz/dt = -dEy/dx, so Ey needs -0.5*va*(Bz_right - Bz_left)
            ey[c11] = vx*bzm - vz*bxm
                      + 0.25*va*(G.bx[c11] - G.bx[c10])
                      - 0.25*va*(G.bz[c11] - G.bz[c01]);
        }
    }

    // Cell updates (conservation + shearing box source terms!)
    #pragma omp parallel for
    for (int i = ng; i < ng + nx; ++i) {
        for (int k = ng; k < ng + nz; ++k) {
            int ic = G.idx(i, k), ip1 = G.idx(i + 1, k), kp1 = G.idx(i, k + 1);
            drho[ic] = -(Fx[ip1].fr  - Fx[ic].fr)/G.dx  - (Fz[kp1].fr  - Fz[ic].fr)/G.dz;
            dmx[ic]  = -(Fx[ip1].fmx - Fx[ic].fmx)/G.dx - (Fz[kp1].fmx - Fz[ic].fmx)/G.dz;
            dmy[ic]  = -(Fx[ip1].fmy - Fx[ic].fmy)/G.dx - (Fz[kp1].fmy - Fz[ic].fmy)/G.dz;
            dmz[ic]  = -(Fx[ip1].fmz - Fx[ic].fmz)/G.dx - (Fz[kp1].fmz - Fz[ic].fmz)/G.dz;
            dby[ic]  = -(Fx[ip1].fby - Fx[ic].fby)/G.dx - (Fz[kp1].fby - Fz[ic].fby)/G.dz;

            // Shearing box source terms (peculiar vy):
            // dmx/dt += +2*Omega*my
            // dmy/dt += (q-2)*Omega*mx
            // dmz/dt += -rho*Omega^2*z  (if stratified)
            // dBy/dt += -q*Omega*Bx_cc
            double om = G.P.omega;
            dmx[ic] += 2.0 * om * G.my[ic];
            dmy[ic] += (G.P.q - 2.0) * om * G.mx[ic];
            if (G.P.stratified) {
                dmz[ic] -= G.rho[ic] * om * om * G.zc(k);
            }
            dby[ic] -= G.P.q * om * G.bx_cc(i, k);
        }
    }

    // Face magnetic updates (exact CT: dBx/dt = +dEy/dz, dBz/dt = -dEy/dx)
    #pragma omp parallel for
    for (int i = ng; i <= ng + nx; ++i) {
        for (int k = ng; k < ng + nz; ++k) {
            dbx[G.idx(i, k)] = (ey[G.idx(i, k + 1)] - ey[G.idx(i, k)]) / G.dz;
        }
    }
    #pragma omp parallel for
    for (int i = ng; i < ng + nx; ++i) {
        for (int k = ng; k <= ng + nz; ++k) {
            dbz[G.idx(i, k)] = -(ey[G.idx(i + 1, k)] - ey[G.idx(i, k)]) / G.dx;
        }
    }

    if (compute_dt) {
        dt_out = G.P.cfl / std::max(max_sx / G.dx + max_sz / G.dz, 1e-12);
    }
}

// Pure non-ideal induction RHS (Ohmic + Hall + Ambipolar) via exact CT
// dBx/dt = +dEy/dz, dBz/dt = -dEy/dx, dBy/dt = dEz/dx - dEx/dz
void nimhd_rhs(Grid& G,
               std::vector<double>& dbx, std::vector<double>& dby, std::vector<double>& dbz) {
    apply_bc(G);
    int ng = G.ng, nx = G.nx, nz = G.nz;
    size_t N = (size_t)G.sx * G.sz;
    dbx.assign(N, 0.0); dby.assign(N, 0.0); dbz.assign(N, 0.0);
    double eO = G.P.eta_O, eH = G.P.eta_H, eAD = G.P.eta_AD;
    if (eO == 0.0 && eH == 0.0 && eAD == 0.0) return;

    // 1. Corner Ey (at left-x, bottom-z corner of cell (i,k))
    std::vector<double> ey(N, 0.0);
    #pragma omp parallel for
    for (int i = ng; i <= ng + nx; ++i) {
        for (int k = ng; k <= ng + nz; ++k) {
            int c00 = G.idx(i - 1, k - 1), c10 = G.idx(i, k - 1);
            int c01 = G.idx(i - 1, k),     c11 = G.idx(i, k);
            // At corner (i,k):
            double jy = (G.bx[c11] - G.bx[c10]) / G.dz - (G.bz[c11] - G.bz[c01]) / G.dx;
            double jx = -0.5 * ((G.by[c01] - G.by[c00]) + (G.by[c11] - G.by[c10])) / G.dz;
            double jz = +0.5 * ((G.by[c10] - G.by[c00]) + (G.by[c11] - G.by[c01])) / G.dx;
            double bx = 0.5 * (G.bx[c10] + G.bx[c11]);
            double bz = 0.5 * (G.bz[c01] + G.bz[c11]);
            double by = 0.25 * (G.by[c00] + G.by[c10] + G.by[c01] + G.by[c11]);
            double bm = std::sqrt(bx*bx + by*by + bz*bz);
            double ex_u = 0.0, ey_u = 0.0, ez_u = 0.0;
            if (bm > 1e-20) { ex_u = bx/bm; ey_u = by/bm; ez_u = bz/bm; }
            double jdot = jx*ex_u + jy*ey_u + jz*ez_u;
            double jxe_y = jz*ex_u - jx*ez_u;
            ey[c11] = eO * jy + eH * jxe_y + eAD * (jy - jdot * ey_u);
        }
    }
    // 2. X-face Ez (at left x-face of cell (i,k))
    std::vector<double> ez(N, 0.0);
    #pragma omp parallel for
    for (int i = ng; i <= ng + nx; ++i) {
        for (int k = ng; k < ng + nz; ++k) {
            int im1 = G.idx(i - 1, k), ic = G.idx(i, k);
            double jz = (G.by[ic] - G.by[im1]) / G.dx;
            double jx = -0.25 * ((G.by[G.idx(i-1,k+1)] - G.by[G.idx(i-1,k-1)])
                               + (G.by[G.idx(i,k+1)]   - G.by[G.idx(i,k-1)])) / G.dz;
            double jy_a = 0.5 * ((G.bx[G.idx(i,k+1)] - G.bx[G.idx(i,k-1)]) / G.dz
                               - 0.5*((G.bz[G.idx(i,k)] - G.bz[G.idx(i-1,k)]) + (G.bz[G.idx(i,k+1)] - G.bz[G.idx(i-1,k+1)])) / G.dx);
            // Cleaner jy at x-face: average of top & bottom corners!
            double jy_top = (G.bx[G.idx(i,k+1)] - G.bx[ic]) / G.dz - (G.bz[G.idx(i,k+1)] - G.bz[G.idx(i-1,k+1)]) / G.dx;
            double jy_bot = (G.bx[ic] - G.bx[G.idx(i,k-1)]) / G.dz - (G.bz[ic] - G.bz[G.idx(i-1,k)]) / G.dx;
            double jy = 0.5 * (jy_top + jy_bot);
            (void)jy_a;
            double bx = G.bx[ic];
            double by = 0.5 * (G.by[im1] + G.by[ic]);
            double bz = 0.25 * (G.bz[im1] + G.bz[G.idx(i-1,k+1)] + G.bz[ic] + G.bz[G.idx(i,k+1)]);
            double bm = std::sqrt(bx*bx + by*by + bz*bz);
            double ex_u = 0.0, ey_u = 0.0, ez_u = 0.0;
            if (bm > 1e-20) { ex_u = bx/bm; ey_u = by/bm; ez_u = bz/bm; }
            double jdot = jx*ex_u + jy*ey_u + jz*ez_u;
            double jxe_z = jx*ey_u - jy*ex_u;
            ez[ic] = eO * jz + eH * jxe_z + eAD * (jz - jdot * ez_u);
        }
    }
    // 3. Z-face Ex (at bottom z-face of cell (i,k))
    std::vector<double> ex(N, 0.0);
    #pragma omp parallel for
    for (int i = ng; i < ng + nx; ++i) {
        for (int k = ng; k <= ng + nz; ++k) {
            int km1 = G.idx(i, k - 1), ic = G.idx(i, k);
            double jx = -(G.by[ic] - G.by[km1]) / G.dz;
            double jz = 0.25 * ((G.by[G.idx(i+1,k-1)] - G.by[G.idx(i-1,k-1)])
                              + (G.by[G.idx(i+1,k)]   - G.by[G.idx(i-1,k)])) / G.dx;
            double jy_l = (G.bx[ic] - G.bx[km1]) / G.dz - (G.bz[ic] - G.bz[G.idx(i-1,k)]) / G.dx;
            double jy_r = (G.bx[G.idx(i+1,k)] - G.bx[G.idx(i+1,k-1)]) / G.dz - (G.bz[G.idx(i+1,k)] - G.bz[ic]) / G.dx;
            double jy = 0.5 * (jy_l + jy_r);
            double bz = G.bz[ic];
            double by = 0.5 * (G.by[km1] + G.by[ic]);
            double bx = 0.25 * (G.bx[km1] + G.bx[G.idx(i+1,k-1)] + G.bx[ic] + G.bx[G.idx(i+1,k)]);
            double bm = std::sqrt(bx*bx + by*by + bz*bz);
            double ex_u = 0.0, ey_u = 0.0, ez_u = 0.0;
            if (bm > 1e-20) { ex_u = bx/bm; ey_u = by/bm; ez_u = bz/bm; }
            double jdot = jx*ex_u + jy*ey_u + jz*ez_u;
            double jxe_x = jy*ez_u - jz*ey_u;
            ex[ic] = eO * jx + eH * jxe_x + eAD * (jx - jdot * ex_u);
        }
    }

    #pragma omp parallel for
    for (int i = ng; i <= ng + nx; ++i)
        for (int k = ng; k < ng + nz; ++k)
            dbx[G.idx(i, k)] = (ey[G.idx(i, k + 1)] - ey[G.idx(i, k)]) / G.dz;
    #pragma omp parallel for
    for (int i = ng; i < ng + nx; ++i)
        for (int k = ng; k <= ng + nz; ++k)
            dbz[G.idx(i, k)] = -(ey[G.idx(i + 1, k)] - ey[G.idx(i, k)]) / G.dx;
    #pragma omp parallel for
    for (int i = ng; i < ng + nx; ++i)
        for (int k = ng; k < ng + nz; ++k)
            dby[G.idx(i, k)] = (ez[G.idx(i + 1, k)] - ez[G.idx(i, k)]) / G.dx
                             - (ex[G.idx(i, k + 1)] - ex[G.idx(i, k)]) / G.dz;
}

// Operator-split step: RK2 ideal + subcycled RK2 non-ideal (Strang would be symmetric; RK2+subcycle is 2nd order in space & stable!)
void step_rk2(Grid& G, double dt) {
    size_t N = (size_t)G.sx * G.sz;
    std::vector<double> r0 = G.rho, mx0 = G.mx, my0 = G.my, mz0 = G.mz, by0 = G.by, bx0 = G.bx, bz0 = G.bz;
    std::vector<double> dr, dmx, dmy, dmz, dby, dbx, dbz;
    double dummy = 0.0;

    // Ideal RK2 (Heun)
    ideal_rhs(G, dummy, dr, dmx, dmy, dmz, dby, dbx, dbz, false);
    for (size_t j = 0; j < N; ++j) {
        G.rho[j] = std::max(1e-3, r0[j] + dt * dr[j]);
        G.mx[j]  = mx0[j] + dt * dmx[j];
        G.my[j]  = my0[j] + dt * dmy[j];
        G.mz[j]  = mz0[j] + dt * dmz[j];
        G.by[j]  = by0[j] + dt * dby[j];
        G.bx[j]  = bx0[j] + dt * dbx[j];
        G.bz[j]  = bz0[j] + dt * dbz[j];
    }
    ideal_rhs(G, dummy, dr, dmx, dmy, dmz, dby, dbx, dbz, false);
    for (size_t j = 0; j < N; ++j) {
        G.rho[j] = std::max(1e-3, 0.5*(r0[j] + G.rho[j] + dt * dr[j]));
        G.mx[j]  = 0.5*(mx0[j] + G.mx[j] + dt * dmx[j]);
        G.my[j]  = 0.5*(my0[j] + G.my[j] + dt * dmy[j]);
        G.mz[j]  = 0.5*(mz0[j] + G.mz[j] + dt * dmz[j]);
        G.by[j]  = 0.5*(by0[j] + G.by[j] + dt * dby[j]);
        G.bx[j]  = 0.5*(bx0[j] + G.bx[j] + dt * dbx[j]);
        G.bz[j]  = 0.5*(bz0[j] + G.bz[j] + dt * dbz[j]);
    }

    // Non-ideal induction subcycled RK2 (if active)
    double e_eff = G.P.eta_O + G.P.eta_AD;
    double e_h   = std::fabs(G.P.eta_H);
    if (e_eff > 0.0 || e_h > 0.0) {
        double h2 = std::min(G.dx, G.dz); h2 = h2 * h2;
        double dt_d = (e_eff > 0.0) ? (0.18 * h2 / e_eff) : 1e30;
        double dt_h = (e_h   > 0.0) ? (0.10 * h2 / e_h)   : 1e30; // RK2 stability for pure dispersive i*w*dt (stable on imag axis up to sqrt(2)!)
        double dt_ni = std::min(dt_d, dt_h);
        int nsub = std::max(1, (int)std::ceil(dt / dt_ni));
        double hs = dt / nsub;
        for (int s = 0; s < nsub; ++s) {
            std::vector<double> bx_a = G.bx, by_a = G.by, bz_a = G.bz;
            std::vector<double> kx, ky, kz;
            // RK3 (SSP-RK3 / RK3 gives generous imaginary-axis stability for Hall whistlers!)
            nimhd_rhs(G, kx, ky, kz);
            for (size_t j = 0; j < N; ++j) { G.bx[j] = bx_a[j] + hs*kx[j]; G.by[j] = by_a[j] + hs*ky[j]; G.bz[j] = bz_a[j] + hs*kz[j]; }
            nimhd_rhs(G, kx, ky, kz);
            for (size_t j = 0; j < N; ++j) { G.bx[j] = 0.75*bx_a[j] + 0.25*(G.bx[j] + hs*kx[j]); G.by[j] = 0.75*by_a[j] + 0.25*(G.by[j] + hs*ky[j]); G.bz[j] = 0.75*bz_a[j] + 0.25*(G.bz[j] + hs*kz[j]); }
            nimhd_rhs(G, kx, ky, kz);
            for (size_t j = 0; j < N; ++j) { G.bx[j] = (bx_a[j] + 2.0*(G.bx[j] + hs*kx[j]))/3.0; G.by[j] = (by_a[j] + 2.0*(G.by[j] + hs*ky[j]))/3.0; G.bz[j] = (bz_a[j] + 2.0*(G.bz[j] + hs*kz[j]))/3.0; }
        }
    }
}

void diagnostics(const Grid& G, double& max_divB, double& alpha_M, double& alpha_R, double& emag, double& ekin, double& bx_rms) {
    int ng = G.ng, nx = G.nx, nz = G.nz;
    max_divB = 0.0; alpha_M = 0.0; alpha_R = 0.0; emag = 0.0; ekin = 0.0; bx_rms = 0.0;
    double p_sum = 0.0;
    double ntot = (double)nx * nz;
    for (int i = ng; i < ng + nx; ++i) {
        for (int k = ng; k < ng + nz; ++k) {
            int ic = G.idx(i, k);
            double divB = std::fabs((G.bx[G.idx(i+1,k)] - G.bx[ic])/G.dx + (G.bz[G.idx(i,k+1)] - G.bz[ic])/G.dz);
            if (divB > max_divB) max_divB = divB;
            double r = G.rho[ic];
            double vx = G.mx[ic]/r, vy = G.my[ic]/r, vz = G.mz[ic]/r;
            double bxc = G.bx_cc(i, k), bzc = G.bz_cc(i, k), byc = G.by[ic];
            alpha_M += -bxc * byc;
            alpha_R += r * vx * vy;
            p_sum   += r * G.P.cs * G.P.cs;
            emag    += 0.5 * (bxc*bxc + byc*byc + bzc*bzc);
            ekin    += 0.5 * r * (vx*vx + vy*vy + vz*vz);
            bx_rms  += bxc * bxc;
        }
    }
    alpha_M /= std::max(p_sum, 1e-30);
    alpha_R /= std::max(p_sum, 1e-30);
    emag /= ntot;
    ekin /= ntot;
    bx_rms = std::sqrt(bx_rms / ntot);
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Usage: subq1b_shearingbox <mode> ...\n"; return 1; }
    std::string mode = argv[1];
    Params P;

    if (mode == "diff_test") {
        // 1D linear sinusoidal decay: Ohmic (eta_O=0.01), AD-perp (Bx0=1 -> J perp B0!), AD-par null (Bz0=1 -> J || B0!)
        P.nx = (argc > 2) ? std::atoi(argv[2]) : 64;
        std::string kind = (argc > 3) ? argv[3] : "ohmic";
        P.nz = 8; P.Lx = 1.0; P.Lz = 0.25; P.omega = 0.0; P.q = 0.0; P.b0 = 0.0;
        double eta_test = 0.01;
        double eps = (kind == "ohmic") ? 1.0 : 1e-4;
        if (kind == "ohmic") { P.eta_O = eta_test; P.eta_AD = 0.0; }
        else                 { P.eta_O = 0.0; P.eta_AD = eta_test; }
        P.t_end = 1.0;
        Grid G(P);
        double k = 2.0 * PI / P.Lx;
        for (int i = G.ng; i < G.ng + G.nx; ++i)
            for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) {
                G.by[G.idx(i, k_)] = eps * std::sin(k * G.xc(i));
                if (kind == "ad_perp") G.bx[G.idx(i, k_)] = 1.0;
                if (kind == "ad_par")  G.bz[G.idx(i, k_)] = 1.0;
            }
        if (kind == "ad_perp") {
            for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) G.bx[G.idx(G.ng + G.nx, k_)] = 1.0;
        }
        apply_bc(G);
        double t = 0.0;
        while (t < P.t_end) {
            double dt = std::min(0.01, P.t_end - t);
            std::vector<double> kx, ky, kz;
            size_t N = (size_t)G.sx * G.sz;
            std::vector<double> bx0, by0, bz0;
            double h2 = std::min(G.dx, G.dz); h2*=h2;
            int nsub = std::max(1, (int)std::ceil(dt / (0.15*h2/eta_test)));
            double hs = dt/nsub;
            for (int s=0; s<nsub; ++s) {
                bx0=G.bx; by0=G.by; bz0=G.bz;
                nimhd_rhs(G, kx, ky, kz);
                for (size_t j=0;j<N;++j){G.bx[j]=bx0[j]+hs*kx[j]; G.by[j]=by0[j]+hs*ky[j]; G.bz[j]=bz0[j]+hs*kz[j];}
                nimhd_rhs(G, kx, ky, kz);
                for (size_t j=0;j<N;++j){G.bx[j]=0.5*(bx0[j]+G.bx[j]+hs*kx[j]); G.by[j]=0.5*(by0[j]+G.by[j]+hs*ky[j]); G.bz[j]=0.5*(bz0[j]+G.bz[j]+hs*kz[j]);}
            }
            t += dt;
        }
        double exact = (kind == "ad_par") ? 1.0 : std::exp(-eta_test * k * k * P.t_end);
        double err = 0.0; int cnt = 0;
        for (int i = G.ng; i < G.ng + G.nx; ++i) {
            double e = G.by[G.idx(i, G.ng)] - eps * exact * std::sin(k * G.xc(i));
            err += e*e; cnt++;
        }
        err = std::sqrt(err / cnt) / eps;
        printf("DIFF_TEST kind=%s nx=%d exact_amp=%.8f rel_l2_err=%.3e\n", kind.c_str(), P.nx, exact, err);
        return 0;
    }

    if (mode == "whistler_test") {
        // Pure Hall whistler wave: B = B0 zhat + eps*(cos(kz) xhat + sin(kz) yhat) -> omega = +eta_H k^2 (rotates phase!)
        P.nx = 8; P.nz = (argc > 2) ? std::atoi(argv[2]) : 64;
        P.Lx = 0.25; P.Lz = 1.0; P.omega = 0.0; P.q = 0.0; P.b0 = 1.0;
        P.eta_H = 0.02; P.t_end = 0.5;
        Grid G(P);
        double k = 2.0 * PI / P.Lz, eps = 1e-4;
        for (int i = G.ng; i < G.ng + G.nx; ++i)
            for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) {
                G.bx[G.idx(i, k_)] = eps * std::cos(k * G.zc(k_));
                G.by[G.idx(i, k_)] = eps * std::sin(k * G.zc(k_));
                G.bz[G.idx(i, k_)] = 1.0;
            }
        double t = 0.0, h2 = G.dz*G.dz;
        while (t < P.t_end) {
            double dt = std::min(0.01, P.t_end - t);
            int nsub = std::max(1, (int)std::ceil(dt / (0.10*h2/P.eta_H)));
            double hs = dt/nsub;
            size_t N = (size_t)G.sx * G.sz;
            std::vector<double> kx, ky, kz;
            for (int s=0; s<nsub; ++s) {
                std::vector<double> bx0=G.bx, by0=G.by, bz0=G.bz;
                nimhd_rhs(G, kx, ky, kz);
                for (size_t j=0;j<N;++j){G.bx[j]=bx0[j]+hs*kx[j]; G.by[j]=by0[j]+hs*ky[j]; G.bz[j]=bz0[j]+hs*kz[j];}
                nimhd_rhs(G, kx, ky, kz);
                for (size_t j=0;j<N;++j){G.bx[j]=0.75*bx0[j]+0.25*(G.bx[j]+hs*kx[j]); G.by[j]=0.75*by0[j]+0.25*(G.by[j]+hs*ky[j]); G.bz[j]=0.75*bz0[j]+0.25*(G.bz[j]+hs*kz[j]);}
                nimhd_rhs(G, kx, ky, kz);
                for (size_t j=0;j<N;++j){G.bx[j]=(bx0[j]+2*(G.bx[j]+hs*kx[j]))/3.0; G.by[j]=(by0[j]+2*(G.by[j]+hs*ky[j]))/3.0; G.bz[j]=(bz0[j]+2*(G.bz[j]+hs*kz[j]))/3.0;}
            }
            t += dt;
        }
        // Check phase shift: exact dBx/dt = -eta_H k^2 dBy, dBy/dt = +eta_H k^2 dBx => phase shifts by +eta_H k^2 t?
        // Bx(t) = eps*cos(kz - w*t), By(t) = eps*sin(kz - w*t) => dBx/dt = +w*By, dBy/dt = -w*Bx => w = -eta_H k^2!
        double om = -P.eta_H * k * k;
        double err = 0.0;
        for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) {
            double e = G.by[G.idx(G.ng, k_)] - eps * std::sin(k * G.zc(k_) - om * P.t_end);
            err += e*e;
        }
        err = std::sqrt(err / G.nz) / eps;
        double amp = std::sqrt(G.bx[G.idx(G.ng, G.ng)]*G.bx[G.idx(G.ng, G.ng)] + G.by[G.idx(G.ng, G.ng)]*G.by[G.idx(G.ng, G.ng)]) / eps;
        printf("WHISTLER_TEST nz=%d rel_err=%.3e amp_ratio=%.8f\n", P.nz, err, amp);
        return 0;
    }

    if (mode == "num_eta_test") {
        // Measure numerical resistivity eta_num via advected sinusoidal By(x) decay (Sadanari+2023 Sec 4.3)
        P.nx = (argc > 2) ? std::atoi(argv[2]) : 64;
        P.nz = 8; P.Lx = 2.0; P.Lz = 0.5; P.omega = 0.0; P.q = 0.0; P.b0 = 0.0; P.t_end = 2.0;
        Grid G(P);
        double k = 2.0 * PI / P.Lx, vx0 = 1.0;
        for (int i = G.ng; i < G.ng + G.nx; ++i)
            for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) {
                G.mx[G.idx(i, k_)] = vx0;
                G.by[G.idx(i, k_)] = 0.01 * std::sin(k * G.xc(i));
            }
        double a0 = 0.01;
        double t = 0.0;
        while (t < P.t_end) {
            std::vector<double> dr, dmx, dmy, dmz, dby, dbx, dbz; double dt;
            ideal_rhs(G, dt, dr, dmx, dmy, dmz, dby, dbx, dbz, true);
            dt = std::min(dt, P.t_end - t);
            step_rk2(G, dt);
            t += dt;
        }
        double a1 = 0.0;
        for (int i = G.ng; i < G.ng + G.nx; ++i) a1 = std::max(a1, std::fabs(G.by[G.idx(i, G.ng)]));
        double eta_num = -std::log(std::max(a1/a0, 1e-12)) / (k*k*P.t_end);
        printf("NUM_ETA nx=%d amp_ratio=%.8f eta_num=%.4e\n", P.nx, a1/a0, eta_num);
        return 0;
    }

    if (mode == "mri_lin_test") {
        // Args: nz b0 eta_O eta_H eta_AD t_end
        P.nx = 8; P.nz = std::atoi(argv[2]);
        P.b0 = std::atof(argv[3]); P.eta_O = std::atof(argv[4]);
        P.eta_H = std::atof(argv[5]); P.eta_AD = std::atof(argv[6]);
        P.t_end = (argc > 7) ? std::atof(argv[7]) : 8.0;
        // Choose Lz = 2*pi / k_target with k_target * |b0| = 0.65 (clean single mode inside MRI band!)
        double k_tgt = 0.65 / std::fabs(P.b0);
        P.Lz = 2.0 * PI / k_tgt;
        P.Lx = 0.25 * P.Lz;
        Grid G(P);
        double eps = 1e-8;
        for (int i = G.ng; i < G.ng + G.nx; ++i)
            for (int k_ = G.ng; k_ < G.ng + G.nz; ++k_) {
                double ph = k_tgt * G.zc(k_);
                G.bx[G.idx(i, k_)] = eps * std::cos(ph);
                G.by[G.idx(i, k_)] = eps * std::sin(ph);
            }
        double t = 0.0;
        double e1 = 0.0, t1 = 0.0, e2 = 0.0, t2 = 0.0;
        while (t < P.t_end) {
            std::vector<double> dr, dmx, dmy, dmz, dby, dbx, dbz; double dt;
            ideal_rhs(G, dt, dr, dmx, dmy, dmz, dby, dbx, dbz, true);
            dt = std::min(dt, P.t_end - t);
            step_rk2(G, dt);
            t += dt;
            double mdb, aM, aR, em, ek, bxr;
            diagnostics(G, mdb, aM, aR, em, ek, bxr);
            if (t1 == 0.0 && t >= 0.70 * P.t_end) { t1 = t; e1 = bxr; }
            if (t <= 0.96 * P.t_end) { t2 = t; e2 = bxr; }
        }
        double sigma_meas = std::log(std::max(e2, 1e-30) / std::max(e1, 1e-30)) / std::max(t2 - t1, 1e-12);
        printf("MRI_LIN nz=%d b0=%.4f eO=%.4f eH=%.4f eAD=%.4f K=%.4f sigma_meas=%.5f\n",
               P.nz, P.b0, P.eta_O, P.eta_H, P.eta_AD, k_tgt*std::fabs(P.b0), sigma_meas);
        return 0;
    }

    if (mode == "box") {
        // Production 2D axisymmetric stratified shearing box:
        // Args: nx nz b0 eta_O eta_H eta_AD t_end out_csv
        P.nx = std::atoi(argv[2]); P.nz = std::atoi(argv[3]);
        P.b0 = std::atof(argv[4]); P.eta_O = std::atof(argv[5]);
        P.eta_H = std::atof(argv[6]); P.eta_AD = std::atof(argv[7]);
        P.t_end = std::atof(argv[8]);
        std::string out_csv = argv[9];
        P.stratified = 1;
        P.Lx = 2.0; P.Lz = 6.0;
        Grid G(P);
        // Seed deterministic multi-mode perturbation (symmetric across runs!)
        unsigned int seed = 424242u;
        auto rng_u = [&]() { seed = 1664525u * seed + 1013904223u; return (seed / 4294967296.0) - 0.5; };
        for (int i = G.ng; i < G.ng + G.nx; ++i) {
            for (int k = G.ng; k < G.ng + G.nz; ++k) {
                double z = G.zc(k);
                double r0 = std::max(1e-3, std::exp(-0.5 * z * z));
                int ic = G.idx(i, k);
                G.rho[ic] = r0;
                double dvx = 0.01 * std::sin(2*PI*G.xc(i)/P.Lx) * std::cos(PI*z/P.Lz) + 0.005 * rng_u();
                double dvy = 0.005 * rng_u();
                G.mx[ic] = r0 * dvx;
                G.my[ic] = r0 * dvy;
                G.bz[ic] = P.b0;
            }
        }
        apply_bc(G);
        std::ofstream f(out_csv);
        f << "t,alpha_M,alpha_R,emag,ekin,max_divB,rho_mid\n";
        double t = 0.0, next_out = 0.0;
        int steps = 0;
        while (t < P.t_end) {
            std::vector<double> dr, dmx, dmy, dmz, dby, dbx, dbz; double dt;
            ideal_rhs(G, dt, dr, dmx, dmy, dmz, dby, dbx, dbz, true);
            dt = std::min(dt, 0.05);
            dt = std::min(dt, P.t_end - t);
            step_rk2(G, dt);
            t += dt; steps++;
            if (t >= next_out - 1e-12 || t >= P.t_end - 1e-12) {
                double mdb, aM, aR, em, ek, bxr;
                diagnostics(G, mdb, aM, aR, em, ek, bxr);
                double rmid = 0.0;
                int km = G.ng + G.nz / 2;
                for (int i = G.ng; i < G.ng + G.nx; ++i) rmid += 0.5*(G.rho[G.idx(i,km-1)] + G.rho[G.idx(i,km)]);
                rmid /= G.nx;
                f << t << "," << aM << "," << aR << "," << em << "," << ek << "," << mdb << "," << rmid << "\n";
                f.flush();
                if (steps % 200 == 0 || t >= P.t_end - 1e-12)
                    fprintf(stderr, "  t=%.2f/%.1f dt=%.3e steps=%d aM=%.4f emag=%.4f divB=%.2e\n", t, P.t_end, dt, steps, aM, em, mdb);
                next_out += 0.25;
            }
        }
        f.close();
        // Save final z-averaged profile
        std::ofstream fp(out_csv + ".zprof");
        fp << "z,rho,bmag2,by\n";
        for (int k = G.ng; k < G.ng + G.nz; ++k) {
            double rm=0, b2=0, bym=0;
            for (int i = G.ng; i < G.ng + G.nx; ++i) {
                int ic = G.idx(i, k);
                double bxc = G.bx_cc(i, k), bzc = G.bz_cc(i, k), byc = G.by[ic];
                rm += G.rho[ic]; b2 += bxc*bxc + byc*byc + bzc*bzc; bym += byc;
            }
            fp << G.zc(k) << "," << rm/G.nx << "," << b2/G.nx << "," << bym/G.nx << "\n";
        }
        fp.close();
        printf("BOX done nx=%d nz=%d b0=%.3f eO=%.4f eH=%.4f eAD=%.4f steps=%d\n", P.nx, P.nz, P.b0, P.eta_O, P.eta_H, P.eta_AD, steps);
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
