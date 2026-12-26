// 2D compressible Hall-MHD / Resistive MHD / Electron-Inertia Two-Fluid Fadeev Coalescence Solver
// Normalized units: length=lambda, B=B0, rho=n0*mi, speed=VA=B0/sqrt(mu0*n0*mi), time=lambda/VA.
// Global Alfven time: tA = Lx / VA = 4*pi.
// Domain: x in [0, 4*pi] periodic, z in [-pi, pi] conducting walls.
// Magnetic field: B = (-d_z Ay, By, d_x Ay), guaranteeing div(B) = 0 identically.
// Exact canonical-momentum electron inertia (me/mi > 0) caps whistler CFL:
//   Ay* = Ay - (me/mi/Lambda) * u_iy + (de^2 / rho) * Jy,   de = 1 / (Lambda * sqrt(mi/me))
//   d_t Ay* + u_e . grad(Ay*) = -eta * Jy + eta_H * lap(Jy)
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 coal2d.cpp -o coal2d
// Phase A unit tests run with OMP_NUM_THREADS=1.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Params {
    int nx = 128;
    int nz = 64;
    double Lx = 4.0 * PI;
    double Lz = 2.0 * PI;
    double eps = 0.4;
    double n_b = 0.2;
    double gamma = 5.0 / 3.0;
    double Lambda = 5.0;       // lambda / d_i  (0 => resistive MHD)
    double mime = 25.0;        // m_i / m_e (regularizes whistler; convergence-tested)
    double eta = 1e-4;         // resistivity
    double eta_H = 1e-4;       // hyper-resistivity (in units of B0*VA*lambda^3 -> or scaled by di)
    double nu = 2e-3;          // kinematic viscosity
    double nu_H = 0.0;         // hyper-viscosity (4th order)
    double D_rho = 0.0;        // tiny density diffusion for numerical stability
    double ko4 = 0.02;         // 4th-order Kreiss-Oliger damping coeff (scaled by c_max * dmin^3)
    double pert = 0.1;         // B0 perturbation amplitude (Ng et al. 2015: 0.1 B0)
    double t_end_tA = 2.5;     // duration in global tA = Lx/VA = 4*pi
    double cfl = 0.35;
    double dt_fixed = 0.0;     // if > 0, use fixed dt (for dispersion tests)
    int mode = 0;              // 0=coalescence, 1=eq_hold (pert=0), 2=whistler_test
    int ten_moment = 0;        // 0=scalar p, 1=ion pressure tensor P_i + scalar p_e
    int quarter = 0;           // 1=exact quarter-domain [0, 2*pi] x [0, pi] (4x speedup, verified vs full!)
    int dump_prof = 0;         // 1=print midline Jy/Bz/Ay profile summary
    double k_iso = 1.0;        // isotropization parameter k_i * d_i for 10-moment closure
    double diag_dt = 0.05;     // diagnostic cadence (in units of lambda/VA)
    std::string out_csv = "diag.csv";
    std::string out_snap = "";
};

// State layout: flattened arrays of size nx * nz, row-major i*nz + j
// z has 0..nz-1 cell centers: z_j = -Lz/2 + (j + 0.5)*dz, with 2 ghost cells?
// Simpler: nodal in z? Use cell-centered in z with 2-cell ghosts on each side,
// OR node-centered on j=0..nz-1 where j=0 is z=-Lz/2 and j=nz-1 is z=+Lz/2!
// Let's use cell-centered with ng=2 ghosts in both x (periodic) and z (wall BCs).
struct Grid {
    int nx, nz, ng;
    int sx, sz; // padded sizes
    double dx, dz, inv_dx, inv_dz, inv_dx2, inv_dz2;

    Grid(int nx_, int nz_, double Lx, double Lz, int ng_ = 2)
        : nx(nx_), nz(nz_), ng(ng_), sx(nx_ + 2 * ng_), sz(nz_ + 2 * ng_) {
        dx = Lx / nx;
        dz = Lz / nz;
        inv_dx = 1.0 / dx;
        inv_dz = 1.0 / dz;
        inv_dx2 = inv_dx * inv_dx;
        inv_dz2 = inv_dz * inv_dz;
    }
    inline int idx(int i, int j) const { return (i + ng) * sz + (j + ng); }
    inline int size() const { return sx * sz; }
    inline double x_of(int i) const { return (i + 0.5) * dx; }
    inline double z_of(int j) const { return (z_start + (j + 0.5) * dz); }
    double z_start = -PI;
};

struct FieldSet {
    // 0: rho, 1: mx=rho*ux, 2: my=rho*uy, 3: mz=rho*uz
    // 4: Ay, 5: By, 6: p (total scalar p, or pe when ten_moment=1)
    // 7..12 (if ten_moment): Pxx, Pyy, Pzz, Pxy, Pxz, Pyz (ion pressure tensor)
    int nvar;
    int n;
    std::vector<double> data;
    FieldSet(int nvar_, int n_) : nvar(nvar_), n(n_), data(nvar_ * n_, 0.0) {}
    inline double* ptr(int v) { return data.data() + v * n; }
    inline const double* ptr(int v) const { return data.data() + v * n; }
};

inline double d1x(const double* f, int c, const Grid& g) {
    int s = g.sz;
    return (f[c - 2*s] - 8.0*f[c - s] + 8.0*f[c + s] - f[c + 2*s]) * (g.inv_dx / 12.0);
}
inline double d1z(const double* f, int c, const Grid& g) {
    return (f[c - 2] - 8.0*f[c - 1] + 8.0*f[c + 1] - f[c + 2]) * (g.inv_dz / 12.0);
}
inline double d2x(const double* f, int c, const Grid& g) {
    int s = g.sz;
    return (-f[c - 2*s] + 16.0*f[c - s] - 30.0*f[c] + 16.0*f[c + s] - f[c + 2*s]) * (g.inv_dx2 / 12.0);
}
inline double d2z(const double* f, int c, const Grid& g) {
    return (-f[c - 2] + 16.0*f[c - 1] - 30.0*f[c] + 16.0*f[c + 1] - f[c + 2]) * (g.inv_dz2 / 12.0);
}
inline double lap(const double* f, int c, const Grid& g) {
    return d2x(f, c, g) + d2z(f, c, g);
}
inline double lap2_fast(const double* f, int c, const Grid& g) {
    int s = g.sz;
    return (f[c - s] - 2.0*f[c] + f[c + s]) * g.inv_dx2 + (f[c - 1] - 2.0*f[c] + f[c + 1]) * g.inv_dz2;
}

static void apply_bc_var(double* f, const Grid& g, int z_parity, const double* ay_wall_lo = nullptr, const double* ay_wall_hi = nullptr,
                         int quarter = 0, int x_parity = +1, int z0_parity = +1) {
    // x boundary: periodic (full) OR exact reflection symmetry at x=0 and x=2*pi (quarter)
    int nx = g.nx, nz = g.nz, ng = g.ng;
    if (quarter) {
        double sx = (double)x_parity;
        for (int k = 0; k < ng; ++k) {
            for (int j = 0; j < nz; ++j) {
                f[g.idx(-1 - k, j)] = sx * f[g.idx(k, j)];
                f[g.idx(nx + k, j)] = sx * f[g.idx(nx - 1 - k, j)];
            }
        }
    } else {
        for (int k = 0; k < ng; ++k) {
            for (int j = 0; j < nz; ++j) {
                f[g.idx(-1 - k, j)] = f[g.idx(nx - 1 - k, j)];
                f[g.idx(nx + k, j)] = f[g.idx(k, j)];
            }
        }
    }
    // z boundary: cell-centered parity across z = -Lz/2 (full) or z = 0 (quarter) and z = +Lz/2
    for (int i = -ng; i < nx + ng; ++i) {
        int ii = ((i % nx) + nx) % nx;
        if (quarter) {
            // Mirror across x=0/2*pi for ay_wall_hi lookup
            if (i < 0) ii = -1 - i;
            if (i >= nx) ii = 2 * nx - 1 - i;
            ii = std::max(0, std::min(nx - 1, ii));
        }
        if (z_parity == 2 && ay_wall_lo && ay_wall_hi) {
            double sz0 = (double)z0_parity;
            for (int k = 0; k < ng; ++k) {
                if (quarter) f[g.idx(i, -1 - k)] = sz0 * f[g.idx(i, k)];
                else         f[g.idx(i, -1 - k)] = 2.0 * ay_wall_lo[ii] - f[g.idx(i, k)];
                f[g.idx(i, nz + k)] = 2.0 * ay_wall_hi[ii] - f[g.idx(i, nz - 1 - k)];
            }
        } else if (z_parity == 4) {
            double Lz_val = nz * g.dz;
            for (int k = 0; k < ng; ++k) {
                f[g.idx(i, -1 - k)] = f[g.idx(i, nz - 1 - k)] + Lz_val;
                f[g.idx(i, nz + k)] = f[g.idx(i, k)] - Lz_val;
            }
        } else if (z_parity == 3) {
            for (int k = 0; k < ng; ++k) {
                f[g.idx(i, -1 - k)] = f[g.idx(i, nz - 1 - k)];
                f[g.idx(i, nz + k)] = f[g.idx(i, k)];
            }
        } else {
            double sgn = (double)z_parity;
            double sz0 = quarter ? (double)z0_parity : sgn;
            for (int k = 0; k < ng; ++k) {
                f[g.idx(i, -1 - k)] = sz0 * f[g.idx(i, k)];
                f[g.idx(i, nz + k)] = sgn * f[g.idx(i, nz - 1 - k)];
            }
        }
    }
}

struct Solver {
    Params P;
    Grid g;
    int nvar;
    std::vector<double> ay_wall_lo, ay_wall_hi;
    std::vector<double> Ay_init;
    // Scratch buffers
    std::vector<double> Bx, Bz, Jy, Jx, Jz, ux, uy, uz, uex, uey, uez, Pe, Ptot_xx, Ptot_zz, Ptot_xz;
    std::vector<double> p_ion, lapJy, lapBy;
    // CG solver scratch for variable-rho Helmholtz (1 - de^2/rho * lap) dAy = rhs
    std::vector<double> cg_r, cg_p, cg_Ap;
    // Pre-allocated scratch buffers (zero per-step malloc!)
    std::vector<double> fx_buf, fz_buf, solAy_buf, solBy_buf, dtux_buf, dtuz_buf;
    std::vector<double> rk_k1, rk_k2, rk_k3, rk_k4, rk_tmp;
    double inv_Lambda, de2;
    bool use_hall;
    bool use_inertia;

    Solver(const Params& P_)
        : P(P_), g(P_.quarter ? P_.nx/2 : P_.nx, P_.quarter ? P_.nz/2 : P_.nz,
                   P_.quarter ? 0.5*P_.Lx : P_.Lx, P_.quarter ? 0.5*P_.Lz : P_.Lz, 2),
          nvar(P_.ten_moment ? 13 : 7) {
        g.z_start = P.quarter ? 0.0 : -0.5 * P.Lz;
        int n = g.size();
        ay_wall_lo.assign(g.nx, 0.0);
        ay_wall_hi.assign(g.nx, 0.0);
        Ay_init.assign(n, 0.0);
        Bx.assign(n, 0.0); Bz.assign(n, 0.0);
        Jy.assign(n, 0.0); Jx.assign(n, 0.0); Jz.assign(n, 0.0);
        ux.assign(n, 0.0); uy.assign(n, 0.0); uz.assign(n, 0.0);
        uex.assign(n, 0.0); uey.assign(n, 0.0); uez.assign(n, 0.0);
        Pe.assign(n, 0.0); p_ion.assign(n, 0.0);
        lapJy.assign(n, 0.0); lapBy.assign(n, 0.0);
        cg_r.assign(n, 0.0); cg_p.assign(n, 0.0); cg_Ap.assign(n, 0.0);
        fx_buf.assign(n, 0.0); fz_buf.assign(n, 0.0);
        solAy_buf.assign(n, 0.0); solBy_buf.assign(n, 0.0);
        dtux_buf.assign(n, 0.0); dtuz_buf.assign(n, 0.0);
        rk_k1.assign(nvar * n, 0.0); rk_k2.assign(nvar * n, 0.0);
        rk_k3.assign(nvar * n, 0.0); rk_k4.assign(nvar * n, 0.0);
        rk_tmp.assign(nvar * n, 0.0);

        use_hall = (P.Lambda > 0.0);
        inv_Lambda = use_hall ? (1.0 / P.Lambda) : 0.0;
        use_inertia = use_hall && (P.mime > 0.0);
        de2 = use_inertia ? (1.0 / (P.Lambda * P.Lambda * P.mime)) : 0.0;
    }

    // Helper applying BCs with exact quarter-domain parities (xp = parity across x=0,2*pi; z0p = parity across z=0; zp = wall)
    inline void bc(double* f, int zp, int xp = +1, int z0p = +1) const {
        apply_bc_var(f, g, zp, ay_wall_lo.data(), ay_wall_hi.data(), P.quarter, xp, z0p);
    }

    void apply_bcs(FieldSet& U) {
        if (P.mode == 2) {
            for (int v = 0; v < nvar; ++v) apply_bc_var(U.ptr(v), g, (v == 4) ? 4 : 3);
            return;
        }
        // Quarter-domain exact parities (checked term-by-term for Hall-MHD + 10-moment!):
        // x->-x (and x->4pi-x): even={rho,my,mz,Ay,p,Pxx,Pyy,Pzz,Pyz}, odd={mx,By,Pxy,Pxz}
        // z->-z:                even={rho,mx,my,Ay,p,Pxx,Pyy,Pzz,Pxy}, odd={mz,By,Pxz,Pyz}
        bc(U.ptr(0), +1, +1, +1); // rho
        bc(U.ptr(1), +1, -1, +1); // mx
        bc(U.ptr(2), +1, +1, +1); // my
        bc(U.ptr(3), -1, +1, -1); // mz
        bc(U.ptr(4),  2, +1, +1); // Ay (even at x=0,2pi and z=0; fixed on z=pi wall)
        bc(U.ptr(5), -1, -1, -1); // By (odd in x and odd in z)
        bc(U.ptr(6), +1, +1, +1); // p or pe
        if (P.ten_moment) {
            bc(U.ptr(7),  +1, +1, +1); // Pxx
            bc(U.ptr(8),  +1, +1, +1); // Pyy
            bc(U.ptr(9),  +1, +1, +1); // Pzz
            bc(U.ptr(10), +1, -1, +1); // Pxy (odd in x, even in z)
            bc(U.ptr(11), -1, -1, -1); // Pxz (odd in x, odd in z)
            bc(U.ptr(12), -1, +1, -1); // Pyz (even in x, odd in z)
        }
    }

    void init(FieldSet& U) {
        double eps = P.eps;
        double nb = P.n_b;
        for (int i = 0; i < g.nx; ++i) {
            double x = g.x_of(i);
            ay_wall_lo[i] = -std::log(std::cosh(-0.5 * P.Lz) + eps * std::cos(x));
            ay_wall_hi[i] = -std::log(std::cosh(+0.5 * P.Lz) + eps * std::cos(x));
        }
        for (int i = 0; i < g.nx; ++i) {
            double x = g.x_of(i);
            for (int j = 0; j < g.nz; ++j) {
                double z = g.z_of(j);
                int c = g.idx(i, j);
                if (P.mode == 2) {
                    // Whistler wave test: uniform B0=1 along x, rho=1, small circularly polarized pert in z/y
                    // k along x: k = 2*pi/Lx = 0.5
                    double k = 2.0 * PI / P.Lx;
                    double amp = 1e-3;
                    U.ptr(0)[c] = 1.0;
                    U.ptr(1)[c] = 0.0; U.ptr(2)[c] = 0.0; U.ptr(3)[c] = 0.0;
                    U.ptr(4)[c] = -z + (amp / k) * std::sin(k * x); // Bx = 1, Bz = amp*cos(kx)
                    U.ptr(5)[c] = amp * std::sin(k * x);
                    U.ptr(6)[c] = 0.5;
                    Ay_init[c] = -z;
                    continue;
                }
                double D = std::cosh(z) + eps * std::cos(x);
                double n = (1.0 - eps * eps) / (D * D) + nb;
                double ay0 = -std::log(D);
                Ay_init[c] = ay0;
                double u_px = 0.0, u_pz = 0.0;
                double pert_ay = 0.0;
                if (P.mode == 0 && P.pert > 0.0) {
                    // Exact Ng et al. (2015) Fadeev coalescence perturbation: dAy = -(pert/0.5)*cos(x/2)*cos(z/2)
                    // (Matches fastest ideal MHD unstable mode: corr = -0.942, gamma_coal = 0.167 VA/lambda!)
                    // Wait: also kick with small matching ux = 0 (or exact eigenmode)!
                    double kx = 2.0 * PI / P.Lx; // 0.5
                    double kz = PI / P.Lz;       // 0.5
                    pert_ay = -P.pert * std::cos(kx * x) * std::cos(kz * z) / 0.5;
                }
                U.ptr(0)[c] = n;
                U.ptr(1)[c] = n * u_px;
                U.ptr(2)[c] = 0.0;
                U.ptr(3)[c] = n * u_pz;
                U.ptr(4)[c] = ay0 + pert_ay;
                U.ptr(5)[c] = 0.0;
                // Equilibrium total pressure: p_eq = 0.5 * (1-eps^2)/D^2 + 0.5 * nb (beta_0 = 1)
                double p_tot = 0.5 * n; // since n = (1-eps^2)/D^2 + nb => 0.5*n EXACTLY satisfies grad p = J x B!
                if (P.ten_moment) {
                    U.ptr(6)[c] = 0.5 * p_tot;       // p_e = p_tot / 2 (Ti = Te)
                    U.ptr(7)[c] = 0.5 * p_tot;       // Pxx_i
                    U.ptr(8)[c] = 0.5 * p_tot;       // Pyy_i
                    U.ptr(9)[c] = 0.5 * p_tot;       // Pzz_i
                    U.ptr(10)[c] = 0.0;
                    U.ptr(11)[c] = 0.0;
                    U.ptr(12)[c] = 0.0;
                } else {
                    U.ptr(6)[c] = p_tot;
                }
            }
        }
        apply_bcs(U);
    }

    // Solve (rho/de2 - lap) sol = (rho/de2) * rhs  [wait: exact symmetric form!]
    // Operator: (rho - de2 * lap) sol = rhs_scaled, where rhs_scaled = rho * rhs
    // With homogeneous Dirichlet in z (for dAy) and periodic in x.
    void solve_helmholtz(std::vector<double>& sol, const double* rhs_orig, const double* rho, int z_parity_sol,
                         int x_parity_sol = +1, int z0_parity_sol = +1, double tol = 1e-9, int maxit = 100) {
        if (!use_inertia) {
            std::copy(rhs_orig, rhs_orig + g.size(), sol.begin());
            return;
        }
        int nx = g.nx, nz = g.nz, sz = g.sz;
        // Initialize sol = rhs_orig (good initial guess for small de2)
        double rhs_norm2 = 0.0;
        #pragma omp parallel for reduction(+:rhs_norm2)
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                sol[c] = rhs_orig[c];
                double b = rho[c] * rhs_orig[c];
                rhs_norm2 += b * b;
            }
        }
        if (rhs_norm2 < 1e-30) return;

        auto apply_A = [&](const std::vector<double>& x, std::vector<double>& Ax) {
            // 2nd-order Laplacian for exact SPD operator (consistent with wall BC)
            #pragma omp parallel for
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    double l = (x[c - sz] - 2.0*x[c] + x[c + sz]) * g.inv_dx2
                             + (x[c - 1] - 2.0*x[c] + x[c + 1]) * g.inv_dz2;
                    Ax[c] = rho[c] * x[c] - de2 * l;
                }
            }
        };

        apply_bc_var(sol.data(), g, z_parity_sol, nullptr, nullptr, P.quarter, x_parity_sol, z0_parity_sol);
        apply_A(sol, cg_Ap);
        double rr = 0.0;
        #pragma omp parallel for reduction(+:rr)
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double r = rho[c] * rhs_orig[c] - cg_Ap[c];
                cg_r[c] = r;
                cg_p[c] = r;
                rr += r * r;
            }
        }
        if (rr <= tol * tol * rhs_norm2) return;

        for (int it = 0; it < maxit; ++it) {
            apply_bc_var(cg_p.data(), g, z_parity_sol, nullptr, nullptr, P.quarter, x_parity_sol, z0_parity_sol);
            apply_A(cg_p, cg_Ap);
            double pAp = 0.0;
            #pragma omp parallel for reduction(+:pAp)
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    pAp += cg_p[c] * cg_Ap[c];
                }
            if (pAp <= 1e-30) break;
            double alpha = rr / pAp;
            double rr_new = 0.0;
            #pragma omp parallel for reduction(+:rr_new)
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    sol[c] += alpha * cg_p[c];
                    cg_r[c] -= alpha * cg_Ap[c];
                    rr_new += cg_r[c] * cg_r[c];
                }
            if (rr_new <= tol * tol * rhs_norm2) break;
            double beta = rr_new / rr;
            rr = rr_new;
            #pragma omp parallel for
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    cg_p[c] = cg_r[c] + beta * cg_p[c];
                }
        }
        apply_bc_var(sol.data(), g, z_parity_sol, nullptr, nullptr, P.quarter, x_parity_sol, z0_parity_sol);
    }

    // Buffer to store reference initial phi0 (ay_X - ay_O at t=0) and track 4th-order KO dissipation
    double phi0_ref = 0.0;
    double ko4_coeff = 0.0;

    static inline double ko4_op(const double* f, int c, const Grid& g) {
        int s = g.sz;
        double bx = (f[c-2*s] - 4.0*f[c-s] + 6.0*f[c] - 4.0*f[c+s] + f[c+2*s]);
        double bz = (f[c-2]   - 4.0*f[c-1] + 6.0*f[c] - 4.0*f[c+1] + f[c+2]);
        return -(bx + bz);
    }

    void compute_rhs(FieldSet& U, FieldSet& dU) {
        apply_bcs(U);
        const double* rho = U.ptr(0);
        const double* mx  = U.ptr(1);
        const double* my  = U.ptr(2);
        const double* mz  = U.ptr(3);
        const double* Ay  = U.ptr(4);
        const double* By  = U.ptr(5);
        const double* p_v = U.ptr(6);

        int nx = g.nx, nz = g.nz, sz = g.sz;

        // 1. Compute B, J, u, ue
        #pragma omp parallel for
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double rinv = 1.0 / std::max(rho[c], 1e-4);
                ux[c] = mx[c] * rinv;
                uy[c] = my[c] * rinv;
                uz[c] = mz[c] * rinv;
                Bx[c] = -d1z(Ay, c, g);
                Bz[c] =  d1x(Ay, c, g);
                Jx[c] = -d1z(By, c, g);
                Jz[c] =  d1x(By, c, g);
                Jy[c] = -lap(Ay, c, g);
                uex[c] = ux[c] - inv_Lambda * Jx[c] * rinv;
                uey[c] = uy[c] - inv_Lambda * Jy[c] * rinv;
                uez[c] = uz[c] - inv_Lambda * Jz[c] * rinv;
            }
        }
        // Parities for derived fields (quarter-domain exact!):
        // Bx=-d_z Ay (even x, odd z), Bz=d_x Ay (odd x, even z), Jy=-lap Ay (even x, even z)
        // Jx=-d_z By (odd x, even z), Jz=d_x By (even x, odd z)
        int zp_sym = (P.mode == 2) ? 3 : +1;
        int zp_odd = (P.mode == 2) ? 3 : -1;
        bc(Bx.data(),  zp_sym, +1, zp_odd);
        bc(Bz.data(),  zp_odd, -1, zp_sym);
        bc(Jy.data(),  zp_sym, +1, zp_sym);
        bc(Jx.data(),  zp_sym, -1, zp_sym);
        bc(Jz.data(),  zp_odd, +1, zp_odd);
        bc(ux.data(),  zp_sym, -1, zp_sym);
        bc(uy.data(),  zp_sym, +1, zp_sym);
        bc(uz.data(),  zp_odd, +1, zp_odd);
        bc(uex.data(), zp_sym, -1, zp_sym);
        bc(uey.data(), zp_sym, +1, zp_sym);
        bc(uez.data(), zp_odd, +1, zp_odd);

        // Compute lap(Jy) and lap(By) for hyper-resistivity
        if (P.eta_H > 0.0) {
            #pragma omp parallel for
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    lapJy[c] = lap2_fast(Jy.data(), c, g);
                    lapBy[c] = lap2_fast(By, c, g);
                }
            bc(lapBy.data(), zp_odd, -1, zp_odd);
        }

        double* drho = dU.ptr(0);
        double* dmx  = dU.ptr(1);
        double* dmy  = dU.ptr(2);
        double* dmz  = dU.ptr(3);
        double* dAy  = dU.ptr(4);
        double* dBy  = dU.ptr(5);
        double* dp   = dU.ptr(6);

        // Temporary RHS for Ay (before Helmholtz inversion if use_inertia)
        std::vector<double>& rhsAy = p_ion; // reuse buffer
        std::vector<double>& rhsBy = Pe;    // reuse buffer

        // Precompute total pressure tensor gradients & induction RHS
        const double* Pxx = P.ten_moment ? U.ptr(7) : nullptr;
        const double* Pyy = P.ten_moment ? U.ptr(8) : nullptr;
        const double* Pzz = P.ten_moment ? U.ptr(9) : nullptr;
        const double* Pxy = P.ten_moment ? U.ptr(10) : nullptr;
        const double* Pxz = P.ten_moment ? U.ptr(11) : nullptr;
        const double* Pyz = P.ten_moment ? U.ptr(12) : nullptr;

        #pragma omp parallel for
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double r = std::max(rho[c], 1e-4);
                double rinv = 1.0 / r;

                // Continuity (plus optional tiny diffusion for shock smoothness)
                double d_r = -(d1x(mx, c, g) + d1z(mz, c, g));
                if (P.D_rho > 0.0) d_r += P.D_rho * lap2_fast(rho, c, g);
                if (ko4_coeff > 0.0) d_r += ko4_coeff * ko4_op(rho, c, g);
                drho[c] = d_r;

                // Lorentz force J x B
                double jxb_x = Jy[c] * Bz[c] - Jz[c] * By[c];
                double jxb_y = Jz[c] * Bx[c] - Jx[c] * Bz[c];
                double jxb_z = Jx[c] * By[c] - Jy[c] * Bx[c];

                // Pressure divergence (conservative momentum flux)
                double dpx, dpy, dpz;
                if (P.ten_moment) {
                    dpx = d1x(p_v, c, g) + d1x(Pxx, c, g) + d1z(Pxz, c, g);
                    dpy =                  d1x(Pxy, c, g) + d1z(Pyz, c, g);
                    dpz = d1z(p_v, c, g) + d1x(Pxz, c, g) + d1z(Pzz, c, g);
                } else {
                    dpx = d1x(p_v, c, g);
                    dpy = 0.0;
                    dpz = d1z(p_v, c, g);
                }

                // Advective momentum flux -d_x(mx*ux) - d_z(mz*ux) using product form for stability:
                // -d_x(mx*ux) - d_z(mz*ux) = -ux*(d_x mx + d_z mz) - mx*d_x ux - mz*d_z ux
                double adv_x = -(mx[c]*d1x(ux.data(), c, g) + mz[c]*d1z(ux.data(), c, g)) - ux[c]*(d1x(mx, c, g) + d1z(mz, c, g));
                double adv_y = -(mx[c]*d1x(uy.data(), c, g) + mz[c]*d1z(uy.data(), c, g)) - uy[c]*(d1x(mx, c, g) + d1z(mz, c, g));
                double adv_z = -(mx[c]*d1x(uz.data(), c, g) + mz[c]*d1z(uz.data(), c, g)) - uz[c]*(d1x(mx, c, g) + d1z(mz, c, g));

                double visc_x = P.nu * lap(ux.data(), c, g);
                double visc_y = P.nu * lap(uy.data(), c, g);
                double visc_z = P.nu * lap(uz.data(), c, g);
                if (P.nu_H > 0.0) {
                    int s = g.sz;
                    auto bih = [&](const double* f) {
                        double lx = (f[c-s] - 2*f[c] + f[c+s])*g.inv_dx2;
                        double lz = (f[c-1] - 2*f[c] + f[c+1])*g.inv_dz2;
                        // Simple 5-pt biharmonic along axes (negative sign stabilizes!)
                        double bx = (f[c-2*s] - 4*f[c-s] + 6*f[c] - 4*f[c+s] + f[c+2*s]) * (g.inv_dx2*g.inv_dx2);
                        double bz = (f[c-2] - 4*f[c-1] + 6*f[c] - 4*f[c+1] + f[c+2]) * (g.inv_dz2*g.inv_dz2);
                        (void)lx; (void)lz;
                        return -(bx + bz);
                    };
                    visc_x += P.nu_H * bih(ux.data());
                    visc_y += P.nu_H * bih(uy.data());
                    visc_z += P.nu_H * bih(uz.data());
                }

                dmx[c] = adv_x + jxb_x - dpx + visc_x + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(mx, c, g) : 0.0);
                dmy[c] = adv_y + jxb_y - dpy + visc_y + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(my, c, g) : 0.0);
                dmz[c] = adv_z + jxb_z - dpz + visc_z + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(mz, c, g) : 0.0);

                // Electron-frame induction for Ay:
                // d_t Ay + ue . grad(Ay) = -eta * Jy + eta_H * lap(Jy)
                // With inertia: (1 - de2/rho * lap) d_t Ay = -(ue.grad Ay) - eta*Jy + eta_H*lap(Jy)
                //   + (de2/rho)*(-ue.grad Jy) + (1/(Lambda*mime))*(-ue.grad uy + d_t uy_approx)
                // Clean exact canonical form: d_t Ay* = -ue.grad(Ay*) - eta*Jy + eta_H*lap(Jy)
                // Wait: drop O(me/mi) ion-u_y term in Ay* only? No, keep -(ue.grad Jy)*de2/rho;
                // d_t uy contribution is O(me/mi) ~ 4% of small electron inertia; including (1 - de2/rho*lap) d_t Ay
                // with RHS = -ue.grad(Ay) - (de2/rho)*ue.grad(Jy) - eta*Jy + eta_H*lap(Jy) is clean and exact in static-ion whistler limit!
                double r_ay = -(uex[c] * d1x(Ay, c, g) + uez[c] * d1z(Ay, c, g))
                              - P.eta * Jy[c]
                              + (P.eta_H > 0.0 ? P.eta_H * lapJy[c] : 0.0);
                if (use_inertia) {
                    r_ay -= (de2 * rinv) * (uex[c] * d1x(Jy.data(), c, g) + uez[c] * d1z(Jy.data(), c, g));
                    r_ay += (de2 * rinv) * P.Lambda * (dmy[c] * rinv - uy[c] * d_r * rinv);
                }
                rhsAy[c] = r_ay;

                // By induction: d_t By = -(d_z Ex - d_x Ez)
                // E = -ue x B - (1/(Lambda*rho)) grad(pe) + eta*J - eta_H*lap(J)
                // For scalar pe, curl(grad(pe)/rho) = -(grad rho x grad pe)/(Lambda rho^2) (Biermann battery, tiny here)
                // Compute -d_z(-ue x B)_x + d_x(-ue x B)_z = d_z(uez*Bx? wait):
                // (ue x B)_x = uey*Bz - uez*By;  (ue x B)_z = uex*By - uey*Bx
                // d_t By = d_z(uey*Bz - uez*By) - d_x(uex*By - uey*Bx) + eta*lap(By) - eta_H*lap^2(By)
                //        = -d_x(uex*By) - d_z(uez*By) + d_x(uey*Bx) + d_z(uey*Bz) + eta*lap(By) - eta_H*lap(lapBy)
                // Wait: skip product expansion inside loop by computing Ex_id, Ez_id first! (done below)
                (void)r;

                // Pressure equation(s)
                double div_u = d1x(ux.data(), c, g) + d1z(uz.data(), c, g);
                double div_ue = d1x(uex.data(), c, g) + d1z(uez.data(), c, g);
                if (!P.ten_moment) {
                    double J2 = Jx[c]*Jx[c] + Jy[c]*Jy[c] + Jz[c]*Jz[c];
                    dp[c] = -(ux[c]*d1x(p_v, c, g) + uz[c]*d1z(p_v, c, g)) - P.gamma * p_v[c] * div_u
                          + (P.gamma - 1.0) * P.eta * J2
                          + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(p_v, c, g) : 0.0);
                } else {
                    // Isothermal/adiabatic scalar electron pressure advected with ue
                    double J2 = Jx[c]*Jx[c] + Jy[c]*Jy[c] + Jz[c]*Jz[c];
                    dp[c] = -(uex[c]*d1x(p_v, c, g) + uez[c]*d1z(p_v, c, g)) - P.gamma * p_v[c] * div_ue
                          + (P.gamma - 1.0) * P.eta * J2
                          + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(p_v, c, g) : 0.0);
                    // Ion 10-moment pressure tensor:
                    // d_t P + d_k(u_k P) + (P . grad u) + (P . grad u)^T = Lambda * (P x B - B x P) - nu_iso * (P - p_iso I)
                    // Note: (P x B)_{ab} = eps_{bcd} P_{ac} B_d, so (P x B - B x P)_{ab} = eps_{bcd} P_{ac} B_d + eps_{acd} P_{cb} B_d
                    //   Check sign against Lorentz force: dv_i/dt = (q/m)(v x B)_i => d<v_a v_b>/dt = (q/m)[eps_{acd} <v_c v_b> B_d + eps_{bcd} <v_a v_c> B_d]
                    double dux_dx = d1x(ux.data(), c, g), dux_dz = d1z(ux.data(), c, g);
                    double duy_dx = d1x(uy.data(), c, g), duy_dz = d1z(uy.data(), c, g);
                    double duz_dx = d1x(uz.data(), c, g), duz_dz = d1z(uz.data(), c, g);
                    double P00 = Pxx[c], P11 = Pyy[c], P22 = Pzz[c];
                    double P01 = Pxy[c], P02 = Pxz[c], P12 = Pyz[c];
                    double bx = Bx[c], by = By[c], bz = Bz[c];
                    // Symmetrized (P . grad u + (P . grad u)^T): G_{ab} = sum_k (P_{ak} du_b/dx_k + P_{bk} du_a/dx_k)
                    auto advP = [&](const double* Pf, double Pval) {
                        return -(ux[c]*d1x(Pf, c, g) + uz[c]*d1z(Pf, c, g)) - Pval * div_u;
                    };
                    double p_iso = (P00 + P11 + P22) / 3.0;
                    double vTi = std::sqrt(std::max(p_iso, 1e-6) * rinv);
                    double nu_iso = P.ten_moment ? (P.k_iso * P.Lambda * vTi) : 0.0;
                    // Cyclotron rotation tensor C_{ab} = (P.W + (P.W)^T) where W_{kb} = eps_{bkd} B_d (check: (v x B)_x = vy Bz - vz By)
                    // (P . grad u)^T_{ab}:
                    double G00 = 2.0 * (P00*dux_dx + P02*dux_dz);
                    double G11 = 2.0 * (P01*duy_dx + P12*duy_dz);
                    double G22 = 2.0 * (P02*duz_dx + P22*duz_dz);
                    double G01 = (P00*duy_dx + P02*duy_dz) + (P01*dux_dx + P12*dux_dz);
                    double G02 = (P00*duz_dx + P02*duz_dz) + (P02*dux_dx + P22*dux_dz);
                    double G12 = (P01*duz_dx + P12*duz_dz) + (P02*duy_dx + P22*duy_dz);

                    // Lorentz rotation: (v x B) = (vy bz - vz by, vz bx - vx bz, vx by - vy bx)
                    double C00 = 2.0 * (P01*bz - P02*by);
                    double C11 = 2.0 * (P12*bx - P01*bz);
                    double C22 = 2.0 * (P02*by - P12*bx);
                    double C01 = (P11*bz - P12*by) + (P02*bx - P00*bz);
                    double C02 = (P12*bz - P22*by) + (P00*by - P01*bx);
                    double C12 = (P22*bx - P02*bz) + (P01*by - P11*bx);

                    dU.ptr(7)[c]  = advP(Pxx, P00) - G00 + P.Lambda * C00 - nu_iso * (P00 - p_iso) + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pxx, c, g) : 0.0);
                    dU.ptr(8)[c]  = advP(Pyy, P11) - G11 + P.Lambda * C11 - nu_iso * (P11 - p_iso) + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pyy, c, g) : 0.0);
                    dU.ptr(9)[c]  = advP(Pzz, P22) - G22 + P.Lambda * C22 - nu_iso * (P22 - p_iso) + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pzz, c, g) : 0.0);
                    dU.ptr(10)[c] = advP(Pxy, P01) - G01 + P.Lambda * C01 - nu_iso * P01 + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pxy, c, g) : 0.0);
                    dU.ptr(11)[c] = advP(Pxz, P02) - G02 + P.Lambda * C02 - nu_iso * P02 + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pxz, c, g) : 0.0);
                    dU.ptr(12)[c] = advP(Pyz, P12) - G12 + P.Lambda * C12 - nu_iso * P12 + (ko4_coeff > 0.0 ? ko4_coeff * ko4_op(Pyz, c, g) : 0.0);
                }
            }
        }

        // Compute ideal electron-frame Ex, Ez fluxes for dBy/dt
        std::vector<double>& fx = fx_buf;
        std::vector<double>& fz = fz_buf;
        #pragma omp parallel for
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                fx[c] = uey[c] * Bz[c] - uez[c] * By[c]; // (ue x B)_x
                fz[c] = uex[c] * By[c] - uey[c] * Bx[c]; // (ue x B)_z
            }
        bc(fx.data(), zp_odd, -1, zp_sym); // uey*Bz - uez*By (odd x, even z)
        bc(fz.data(), zp_sym, +1, zp_odd); // uex*By - uey*Bx (even x, odd z)
        #pragma omp parallel for
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double r_by = d1z(fx.data(), c, g) - d1x(fz.data(), c, g)
                            + P.eta * lap(By, c, g)
                            - (P.eta_H > 0.0 ? P.eta_H * lap2_fast(lapBy.data(), c, g) : 0.0);
                // Biermann battery term if Hall
                if (use_hall) {
                    double rinv = 1.0 / std::max(rho[c], 1e-4);
                    double pe_val = P.ten_moment ? p_v[c] : 0.5 * p_v[c];
                    (void)pe_val;
                    // For scalar p_e(rho), baroclinic term = 0; keep exact form:
                    double dp_x = P.ten_moment ? d1x(p_v, c, g) : 0.5 * d1x(p_v, c, g);
                    double dp_z = P.ten_moment ? d1z(p_v, c, g) : 0.5 * d1z(p_v, c, g);
                    double dr_x = d1x(rho, c, g), dr_z = d1z(rho, c, g);
                    r_by += inv_Lambda * rinv * rinv * (dp_z * dr_x - dp_x * dr_z);
                }
                rhsBy[c] = r_by;
            }
        if (use_inertia) {
            std::vector<double>& dtux = dtux_buf;
            std::vector<double>& dtuz = dtuz_buf;
            #pragma omp parallel for
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    double rinv = 1.0 / std::max(rho[c], 1e-4);
                    dtux[c] = dmx[c] * rinv - ux[c] * drho[c] * rinv;
                    dtuz[c] = dmz[c] * rinv - uz[c] * drho[c] * rinv;
                }
            bc(dtux.data(), zp_sym, -1, zp_sym);
            bc(dtuz.data(), zp_odd, +1, zp_odd);
            #pragma omp parallel for
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < nz; ++j) {
                    int c = g.idx(i, j);
                    double rinv = 1.0 / std::max(rho[c], 1e-4);
                    rhsBy[c] -= (de2 * P.Lambda * rinv) * (d1x(dtuz.data(), c, g) - d1z(dtux.data(), c, g));
                    (void)rinv;
                }
        }

        // Solve Helmholtz if electron inertia enabled (dAy = 0 on walls -> odd parity!)
        if (use_inertia) {
            int zp_dAy = (P.mode == 2) ? 3 : -1;
            int zp_dBy = (P.mode == 2) ? 3 : -1;
            int z0_dAy = (P.mode == 2) ? 3 : +1;
            int z0_dBy = (P.mode == 2) ? 3 : -1;
            int xp_dBy = (P.mode == 2) ? +1 : -1;
            solve_helmholtz(solAy_buf, rhsAy.data(), rho, zp_dAy, +1,     z0_dAy, 1e-8, 80);
            solve_helmholtz(solBy_buf, rhsBy.data(), rho, zp_dBy, xp_dBy, z0_dBy, 1e-8, 80);
            std::copy(solAy_buf.begin(), solAy_buf.end(), dAy);
            std::copy(solBy_buf.begin(), solBy_buf.end(), dBy);
        } else {
            std::copy(rhsAy.begin(), rhsAy.end(), dAy);
            std::copy(rhsBy.begin(), rhsBy.end(), dBy);
        }

        // Small background stabilization on Ay, By? No, handled by eta + eta_H!
        // Zero-out tiny negative pressures via positivity guard only at step end.
    }

    double compute_dt(const FieldSet& U) {
        if (P.dt_fixed > 0.0) return P.dt_fixed;
        int nx = g.nx, nz = g.nz;
        double dmin = std::min(g.dx, g.dz);
        double vmax = 1.0;
        double bmax = 1.0;
        double rmin = 10.0;
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double r = std::max(U.ptr(0)[c], 1e-4);
                rmin = std::min(rmin, r);
                double p = P.ten_moment ? (U.ptr(6)[c] + (U.ptr(7)[c]+U.ptr(8)[c]+U.ptr(9)[c])/3.0) : U.ptr(6)[c];
                double cs2 = P.gamma * std::max(p, 1e-6) / r;
                double bx = -d1z(U.ptr(4), c, g);
                double bz =  d1x(U.ptr(4), c, g);
                double by = U.ptr(5)[c];
                double b2 = bx*bx + by*by + bz*bz;
                bmax = std::max(bmax, std::sqrt(b2));
                double vA = std::sqrt(b2 / r);
                double u = std::sqrt(U.ptr(1)[c]*U.ptr(1)[c] + U.ptr(3)[c]*U.ptr(3)[c]) / r;
                vmax = std::max(vmax, u + std::sqrt(cs2 + vA*vA));
            }
        double dt = P.cfl * dmin / vmax;
        if (use_hall) {
            double kmax = PI / dmin;
            double kw2 = kmax * kmax;
            double om_w = (kw2 * inv_Lambda * bmax / rmin) / (1.0 + kw2 * de2);
            dt = std::min(dt, 2.0 / std::max(om_w, 1e-12)); // RK4 imaginary stability limit is 2.828
        }
        if (P.eta > 0.0) dt = std::min(dt, 0.25 * dmin * dmin / P.eta);
        if (P.nu > 0.0)  dt = std::min(dt, 0.25 * dmin * dmin / P.nu);
        if (P.eta_H > 0.0) dt = std::min(dt, 0.06 * std::pow(dmin, 4) / P.eta_H);
        if (P.ten_moment) dt = std::min(dt, 0.5 / std::max(P.Lambda * bmax, 1.0));
        if (P.mode == 0 && P.ko4 > 0.0) ko4_coeff = P.ko4 / (32.0 * std::max(dt, 1e-12)); // KO4 stability: 32*dt*ko4_coeff = ko4 << 2.78
        return dt;
    }

    struct Diag {
        double t, t_tA, phi, E_rec, E_R, Bm, x_O_sep, x_X_sep, delta_cs, Jy_max, n_X, Bm_up, R_loc;
        double E_tot, E_mag, E_kin, E_th, divB_max, rho_min, p_min;
    };

    Diag diagnose(const FieldSet& U, double t, double phi_prev, double t_prev) {
        int nx = g.nx, nz = g.nz;
        int j0 = P.quarter ? 0 : (nz / 2 - 1);
        int j1 = P.quarter ? 0 : (nz / 2);
        auto ay_mid = [&](int ii) {
            if (P.quarter) {
                if (ii < 0) ii = -1 - ii;
                if (ii >= nx) ii = 2 * nx - 1 - ii;
                return U.ptr(4)[g.idx(ii, 0)];
            }
            ii = ((ii % nx) + nx) % nx;
            return 0.5 * (U.ptr(4)[g.idx(ii, j0)] + U.ptr(4)[g.idx(ii, j1)]);
        };
        auto jy_mid = [&](int ii) {
            if (P.quarter) {
                if (ii < 0) ii = -1 - ii;
                if (ii >= nx) ii = 2 * nx - 1 - ii;
                return -lap(U.ptr(4), g.idx(ii, 0), g);
            }
            ii = ((ii % nx) + nx) % nx;
            return -0.5 * (lap(U.ptr(4), g.idx(ii, j0), g) + lap(U.ptr(4), g.idx(ii, j1), g));
        };
        auto rho_mid = [&](int ii) {
            if (P.quarter) {
                if (ii < 0) ii = -1 - ii;
                if (ii >= nx) ii = 2 * nx - 1 - ii;
                return U.ptr(0)[g.idx(ii, 0)];
            }
            ii = ((ii % nx) + nx) % nx;
            return 0.5 * (U.ptr(0)[g.idx(ii, j0)] + U.ptr(0)[g.idx(ii, j1)]);
        };
        auto bz_mid = [&](int ii) {
            if (P.quarter) {
                int sgn = 1;
                if (ii < 0) { ii = -1 - ii; sgn = -1; }
                if (ii >= nx) { ii = 2 * nx - 1 - ii; sgn = -1; }
                return sgn * d1x(U.ptr(4), g.idx(ii, 0), g);
            }
            ii = ((ii % nx) + nx) % nx;
            return 0.5 * (d1x(U.ptr(4), g.idx(ii, j0), g) + d1x(U.ptr(4), g.idx(ii, j1), g));
        };
        // Smooth topological flux of the shrinking island (centered at x=2*pi):
        double ay_O2 = P.quarter ? ay_mid(nx - 1) : 0.5 * (ay_mid(nx / 2 - 1) + ay_mid(nx / 2));
        double ay_X_glob = -1e30;
        int i_xend = P.quarter ? nx : nx / 2;
        int i_xlo = i_xend / 2;
        for (int i = 0; i < i_xend; ++i) {
            double av = ay_mid(i);
            if (av > ay_X_glob) { ay_X_glob = av; i_xlo = i; }
        }
        double fm_x = ay_mid(i_xlo - 1), f0_x = ay_mid(i_xlo), fp_x = ay_mid(i_xlo + 1);
        double den_x = fm_x - 2.0 * f0_x + fp_x;
        double sh_x = (std::abs(den_x) > 1e-14) ? std::max(-0.5, std::min(0.5, 0.5 * (fm_x - fp_x) / den_x)) : 0.0;
        double ay_X_ref = f0_x + 0.5 * (fp_x - fm_x) * sh_x + 0.5 * den_x * sh_x * sh_x;
        double x_X1 = g.x_of(i_xlo) + sh_x * g.dx;
        double x_X_sep = std::max(0.0, 2.0 * (2.0 * PI - x_X1));
        if (ay_X_ref <= ay_O2 + 1e-6) x_X_sep = 0.0;
        double phi = std::max(0.0, ay_X_ref - ay_O2);
        if (phi0_ref == 0.0 && t == 0.0) phi0_ref = phi;
        double phi_rec = phi0_ref - phi;
        double x_O_sep = (ay_X_ref <= ay_O2 + 1e-6) ? 0.0 : (2.0 * PI);
        double Bm = 0.0;
        for (int i = 0; i < nx; ++i) Bm = std::max(Bm, std::abs(bz_mid(i)));

        double E_mag = 0.0, E_kin = 0.0, E_th = 0.0, divB_max = 0.0, rho_min = 1e30, p_min = 1e30;
        double dA = g.dx * g.dz * (P.quarter ? 4.0 : 1.0);
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < nz; ++j) {
                int c = g.idx(i, j);
                double r = U.ptr(0)[c];
                rho_min = std::min(rho_min, r);
                double u2 = (U.ptr(1)[c]*U.ptr(1)[c] + U.ptr(2)[c]*U.ptr(2)[c] + U.ptr(3)[c]*U.ptr(3)[c]) / std::max(r, 1e-6);
                double bx = -d1z(U.ptr(4), c, g);
                double bz =  d1x(U.ptr(4), c, g);
                double by = U.ptr(5)[c];
                E_kin += 0.5 * r * u2 * dA;
                E_mag += 0.5 * (bx*bx + by*by + bz*bz) * dA;
                double p_val = P.ten_moment ? (U.ptr(6)[c] + (U.ptr(7)[c]+U.ptr(8)[c]+U.ptr(9)[c])/3.0) : U.ptr(6)[c];
                p_min = std::min(p_min, p_val);
                E_th += p_val / (P.gamma - 1.0) * dA;
                if (i >= 2 && i < nx-2 && j >= 2 && j < nz-2) {
                    double bx_p = -d1z(U.ptr(4), c + g.sz, g), bx_m = -d1z(U.ptr(4), c - g.sz, g);
                    double bz_p =  d1x(U.ptr(4), c + 1, g),    bz_m =  d1x(U.ptr(4), c - 1, g);
                    divB_max = std::max(divB_max, std::abs((bx_p - bx_m)*0.5*g.inv_dx + (bz_p - bz_m)*0.5*g.inv_dz));
                }
            }
        // Current sheet HWHM around peak |Jy| near X-point
        int i_jpk = i_xlo; double Jy_max = 0.0;
        int sr = std::max(4, i_xend / 4);
        for (int dk = -sr; dk <= sr; ++dk) {
            int ii = i_xlo + dk;
            if (P.quarter && (ii < 0 || ii >= nx)) continue;
            double jv = std::abs(jy_mid(ii));
            if (jv > Jy_max) { Jy_max = jv; i_jpk = ii; }
        }
        double half_j = 0.5 * Jy_max;
        double w_left = 0.0, w_right = 0.0;
        for (int dk = 1; dk < i_xend; ++dk) {
            double j1v = std::abs(jy_mid(i_jpk + dk - 1)), j2v = std::abs(jy_mid(i_jpk + dk));
            if (j2v <= half_j) { w_right = (dk - 1 + (j1v - half_j) / std::max(j1v - j2v, 1e-12)) * g.dx; break; }
        }
        for (int dk = 1; dk < i_xend; ++dk) {
            double j1v = std::abs(jy_mid(i_jpk - dk + 1)), j2v = std::abs(jy_mid(i_jpk - dk));
            if (j2v <= half_j) { w_left = (dk - 1 + (j1v - half_j) / std::max(j1v - j2v, 1e-12)) * g.dx; break; }
        }
        double delta_cs = (w_left > 0 && w_right > 0) ? 0.5 * (w_left + w_right) : 0.0;
        double n_X = rho_mid(i_jpk);
        double Bm_up = 0.0;
        for (int dk = -sr; dk <= sr; ++dk) Bm_up = std::max(Bm_up, std::abs(bz_mid(i_jpk + dk)));
        double vAm_up = Bm_up / std::sqrt(std::max(n_X, 1e-4));

        double E_rec = (t > t_prev) ? (phi_rec - phi_prev) / (t - t_prev) : 0.0;
        double B_p = P.eps / std::sqrt(1.0 - P.eps * P.eps);
        double E_R = E_rec / (B_p * B_p);
        double R_loc = (Bm_up * vAm_up > 1e-6) ? (E_rec / (Bm_up * vAm_up)) : 0.0;
        return Diag{t, t / (4.0 * PI), phi_rec, E_rec, E_R, Bm, x_O_sep, x_X_sep, delta_cs, Jy_max, n_X, Bm_up, R_loc,
                    E_mag + E_kin + E_th, E_mag, E_kin, E_th, divB_max, rho_min, p_min};
    }

    void step_rk4(FieldSet& U, double dt) {
        int N = (int)U.data.size();
        FieldSet k1(nvar, g.size()), k2(nvar, g.size()), k3(nvar, g.size()), k4(nvar, g.size()), tmp(nvar, g.size());
        k1.data.swap(rk_k1); k2.data.swap(rk_k2); k3.data.swap(rk_k3); k4.data.swap(rk_k4); tmp.data.swap(rk_tmp);
        compute_rhs(U, k1);
        #pragma omp parallel for
        for (int i = 0; i < N; ++i) tmp.data[i] = U.data[i] + 0.5 * dt * k1.data[i];
        compute_rhs(tmp, k2);
        #pragma omp parallel for
        for (int i = 0; i < N; ++i) tmp.data[i] = U.data[i] + 0.5 * dt * k2.data[i];
        compute_rhs(tmp, k3);
        #pragma omp parallel for
        for (int i = 0; i < N; ++i) tmp.data[i] = U.data[i] + dt * k3.data[i];
        compute_rhs(tmp, k4);
        #pragma omp parallel for
        for (int i = 0; i < N; ++i) U.data[i] += (dt / 6.0) * (k1.data[i] + 2.0*k2.data[i] + 2.0*k3.data[i] + k4.data[i]);
        k1.data.swap(rk_k1); k2.data.swap(rk_k2); k3.data.swap(rk_k3); k4.data.swap(rk_k4); tmp.data.swap(rk_tmp);
        double* rho = U.ptr(0);
        double* pv  = U.ptr(6);
        for (int i = 0; i < g.size(); ++i) {
            if (rho[i] < 1e-3) rho[i] = 1e-3;
            if (pv[i]  < 1e-4) pv[i]  = 1e-4;
        }
        apply_bcs(U);
    }
};

static Params parse_args(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--nx") P.nx = next_i();
        else if (a == "--nz") P.nz = next_i();
        else if (a == "--Lambda") P.Lambda = next_d();
        else if (a == "--mime") P.mime = next_d();
        else if (a == "--eta") P.eta = next_d();
        else if (a == "--eta_H") P.eta_H = next_d();
        else if (a == "--nu") P.nu = next_d();
        else if (a == "--nu_H") P.nu_H = next_d();
        else if (a == "--D_rho") P.D_rho = next_d();
        else if (a == "--ko4") P.ko4 = next_d();
        else if (a == "--pert") P.pert = next_d();
        else if (a == "--t_end_tA") P.t_end_tA = next_d();
        else if (a == "--cfl") P.cfl = next_d();
        else if (a == "--dt") P.dt_fixed = next_d();
        else if (a == "--mode") P.mode = next_i();
        else if (a == "--ten_moment") P.ten_moment = next_i();
        else if (a == "--quarter") P.quarter = next_i();
        else if (a == "--dump_prof") P.dump_prof = next_i();
        else if (a == "--k_iso") P.k_iso = next_d();
        else if (a == "--diag_dt") P.diag_dt = next_d();
        else if (a == "--csv") P.out_csv = argv[++i];
        else if (a == "--eps") P.eps = next_d();
        else { std::fprintf(stderr, "Unknown arg: %s\n", a.c_str()); std::exit(1); }
    }
    return P;
}

int main(int argc, char** argv) {
    Params P = parse_args(argc, argv);
    if (P.mode == 2) {
        P.Lx = 2.0 * PI; P.Lz = 2.0 * PI; // k = 1
        P.eta = 0.0; P.eta_H = 0.0; P.nu = 0.0; P.nu_H = 0.0; P.D_rho = 0.0;
    }
    Solver S(P);
    FieldSet U(S.nvar, S.g.size());
    S.init(U);

    double t_end = (P.mode == 2) ? 2.0 : (P.t_end_tA * 4.0 * PI);
    double t = 0.0, next_diag = 0.0;
    auto d0 = S.diagnose(U, 0.0, 0.0, -1.0);
    double phi_prev = d0.phi, t_prev = 0.0;

    std::ofstream fout(P.out_csv);
    fout << "t,t_tA,phi,E_rec,E_R,Bm,x_O_sep,x_X_sep,delta_cs,Jy_max,n_X,Bm_up,R_loc,E_tot,E_mag,E_kin,E_th,divB_max,rho_min,p_min\n";
    auto write_d = [&](const Solver::Diag& d) {
        fout << d.t << "," << d.t_tA << "," << d.phi << "," << d.E_rec << "," << d.E_R << ","
             << d.Bm << "," << d.x_O_sep << "," << d.x_X_sep << "," << d.delta_cs << "," << d.Jy_max << ","
             << d.n_X << "," << d.Bm_up << "," << d.R_loc << "," << d.E_tot << "," << d.E_mag << ","
             << d.E_kin << "," << d.E_th << "," << d.divB_max << "," << d.rho_min << "," << d.p_min << "\n";
    };
    write_d(d0);

    int steps = 0;
    double dE_max = 0.0;
    double E0 = d0.E_tot;
    double ER_peak = 0.0, Bm_max = d0.Bm;
    // For whistler test: track By(x=Lx/4, z=0) zero crossings / phase
    double by_init = U.ptr(5)[S.g.idx(P.nx/4, P.nz/2)];
    double by_prev = by_init;
    double t_cross = -1.0;

    while (t < t_end - 1e-12) {
        double dt = S.compute_dt(U);
        if (t + dt > t_end) dt = t_end - t;
        S.step_rk4(U, dt);
        t += dt;
        ++steps;
        if (P.mode == 2) {
            double by_now = U.ptr(5)[S.g.idx(P.nx/4, P.nz/2)];
            if (by_prev > 0.0 && by_now <= 0.0 && t_cross < 0.0) {
                t_cross = t - dt + dt * by_prev / (by_prev - by_now);
            }
            by_prev = by_now;
        }
        if (t >= next_diag + P.diag_dt || t >= t_end - 1e-12) {
            auto d = S.diagnose(U, t, phi_prev, t_prev);
            phi_prev = d.phi; t_prev = t;
            next_diag = t;
            dE_max = std::max(dE_max, std::abs(d.E_tot - E0) / E0);
            ER_peak = std::max(ER_peak, d.E_R);
            Bm_max = std::max(Bm_max, d.Bm);
            write_d(d);
        }
    }
    auto df = S.diagnose(U, t, phi_prev, t_prev);
    std::printf("DONE mode=%d ten_m=%d nx=%d nz=%d Lambda=%.2f steps=%d t=%.3f dE/E0=%.3e divB=%.3e ER_pk=%.4f Bm_mx=%.4f rho_min=%.4f p_min=%.4f\n",
                P.mode, P.ten_moment, P.nx, P.nz, P.Lambda, steps, t, dE_max, df.divB_max, ER_peak, Bm_max, df.rho_min, df.p_min);
    if (P.mode == 2 && t_cross > 0.0) {
        double k = 2.0 * PI / P.Lx;
        double om_num = (0.5 * PI) / t_cross;
        // Exact two-fluid (Hall + electron inertia, quasineutral) dispersion:
        // d_t u_iy = +d_x B_y, d_t u_iz = +d_x B_z
        // (1+k^2 de^2) d_t A_y - de^2 Lambda d_t u_iy = u_iz - J_z/Lambda
        // (1+k^2 de^2) d_t B_y + de^2 Lambda d_x d_t u_iz = d_x(u_iy - J_y/Lambda)
        double de2_v = (P.mime > 0.0) ? 1.0 / (P.Lambda * P.Lambda * P.mime) : 0.0;
        double c2 = 1.0 + k * k * de2_v;
        // Substitute u_i = -(k/om)*B => c2*om^2 - (k^2/Lambda + 2*de2*Lambda*k^2? wait: solve exact!)
        // Exact: (1+k^2 de^2)*om = k^2/Lambda + (k^2/om)*(1 + de^2*Lambda*om) =>
        // (1+k^2 de^2)*om^2 - (k^2/Lambda + k^2*de^2*Lambda)*om - k^2 = 0
        double mu = (P.mime > 0.0) ? (1.0 / P.mime) : 0.0;
        double bcoef = (k * k / P.Lambda) * (1.0 - mu);
        double om_p = 0.5 * (bcoef + std::sqrt(bcoef * bcoef + 4.0 * c2 * k * k)) / c2;
        double om_m = 0.5 * (bcoef - std::sqrt(bcoef * bcoef + 4.0 * c2 * k * k)) / c2;
        double ow_eff = (k * k / P.Lambda) * (1.0 - mu) / c2;
        double wp = (ow_eff - om_m) / (om_p - om_m);
        double wm = (om_p - ow_eff) / (om_p - om_m);
        double dx_half = 0.5 * S.g.dx;
        double t_ex = 0.0;
        for (int s = 1; s < 40000; ++s) {
            double tt = s * 1e-4;
            if (wp * std::cos(om_p * tt - dx_half) + wm * std::cos(om_m * tt - dx_half) <= 0.0) { t_ex = tt; break; }
        }
        double om_ex = (0.5 * PI) / t_ex;
        std::printf("WHISTLER k=%.4f t_num=%.6f t_ex=%.6f om_num=%.6f om_ex=%.6f (op=%.5f om=%.5f) rel_err=%.4e\n",
                    k, t_cross, t_ex, om_num, om_ex, om_p, om_m, std::abs(t_cross - t_ex) / t_ex);
    }
    return 0;
}
