/*
 * stokes_slab.c
 *
 * 2D incompressible Boussinesq variable-viscosity streamfunction Stokes +
 * conservative implicit thermal diffusion + RK2 marker-in-cell solver for:
 *   mode = 0: Cartesian regional box (free-slip impermeable walls, optional top OP Dirichlet u_x)
 *   mode = 1: Periodic flat Cartesian mantle (interleaved columns, free-slip top & CMB)
 *   mode = 2: Cylindrical polar annulus mantle (conservative rigid-body-nullspace shear stencil,
 *             interleaved columns, free-slip top & CMB)
 *
 * Compiled with:
 *   gcc -O3 -Wall -Wextra -shared -fPIC stokes_slab.c -lopenblas -lm -o libstokes_slab.so
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Fortran LAPACK banded SPD Cholesky factorization and solve */
extern void dpbtrf_(const char *uplo, const int *n, const int *kd,
                    double *ab, const int *ldab, int *info);
extern void dpbtrs_(const char *uplo, const int *n, const int *kd,
                    const int *nrhs, const double *ab, const int *ldab,
                    double *b, const int *ldb, int *info);

/* Interleaved column ordering for periodic / annulus domains:
 * Maps logical column i in [0, nx-1] -> interleaved rank p in [0, nx-1].
 * Cyclic neighbors (i, i+1) have |p(i) - p(i+1)| <= 2; distance-2 neighbors <= 4.
 */
static inline int col_rank_periodic(int i, int nx) {
    if (i < 0) i += nx;
    if (i >= nx) i -= nx;
    int half = (nx + 1) / 2;
    if (i < half) {
        return 2 * i;
    } else {
        return 2 * (nx - 1 - i) + 1;
    }
}

/* Map node (i, j) to interior DOF index in [0, ndof-1], or -1 if boundary/fixed. */
static inline int dof_index(int i, int j, int nx, int nz, int mode) {
    int mz = nz - 2;
    if (j <= 0 || j >= nz - 1) return -1;
    if (mode == 0) {
        if (i <= 0 || i >= nx - 1) return -1;
        return (i - 1) * mz + (j - 1);
    } else {
        int ii = i % nx;
        if (ii < 0) ii += nx;
        int r = col_rank_periodic(ii, nx);
        return r * mz + (j - 1);
    }
}

/* Add val to upper-band storage A(row, col) with row <= col, kd half-bandwidth. */
static inline void add_sym_band(double *ab, int ldab, int kd, int r, int c, double val) {
    if (r > c) {
        int tmp = r; r = c; c = tmp;
    }
    int d = c - r;
    if (d <= kd) {
        ab[(size_t)c * (size_t)ldab + (size_t)(kd - d)] += val;
    }
}

/*
 * Check exact discrete 2*eps_rtheta on a cylindrical annulus grid for a supplied
 * nodal streamfunction psi[i*nz + j]. Used to verify machine-precision rigid-body
 * rotation nullspace on arbitrary non-uniform radial grids.
 */
void annulus_shear_check(int nx, int nz, const double *s_nodes, const double *z_nodes,
                         double Rs, const double *psi, double *out_2ert) {
    double *r = (double *)malloc((size_t)nz * sizeof(double));
    double *dz = (double *)malloc((size_t)(nz - 1) * sizeof(double));
    double *dth = (double *)malloc((size_t)nx * sizeof(double));
    double L = 2.0 * M_PI * Rs;
    for (int j = 0; j < nz; ++j) r[j] = Rs - z_nodes[j];
    for (int j = 0; j < nz - 1; ++j) dz[j] = z_nodes[j + 1] - z_nodes[j];
    for (int i = 0; i < nx; ++i) {
        double ds = (i < nx - 1) ? (s_nodes[i + 1] - s_nodes[i])
                                 : (s_nodes[0] + L - s_nodes[nx - 1]);
        dth[i] = ds / Rs;
    }
    memset(out_2ert, 0, (size_t)nx * (size_t)nz * sizeof(double));
    for (int i = 0; i < nx; ++i) {
        int im = (i == 0) ? (nx - 1) : (i - 1);
        int ip = (i == nx - 1) ? 0 : (i + 1);
        double dth_m = dth[im];
        double dth_p = dth[i];
        double dth_bar = 0.5 * (dth_m + dth_p);
        for (int j = 1; j < nz - 1; ++j) {
            double rj = r[j];
            double rm = 0.5 * (r[j - 1] + r[j]);   /* r_{j-1/2} */
            double rp = 0.5 * (r[j] + r[j + 1]);   /* r_{j+1/2} */
            double dzm = dz[j - 1];
            double dzp = dz[j];
            double dzbar = 0.5 * (dzm + dzp);
            double fm = (psi[i * nz + (j - 1)] - psi[i * nz + j]) / (rm * dzm);
            double fp = (psi[i * nz + j] - psi[i * nz + (j + 1)]) / (rp * dzp);
            double rad_term = (rj / dzbar) * (fp - fm);
            double ang_term = (1.0 / (rj * rj * dth_bar)) *
                              ((psi[ip * nz + j] - psi[i * nz + j]) / dth_p -
                               (psi[i * nz + j] - psi[im * nz + j]) / dth_m);
            out_2ert[i * nz + j] = rad_term + ang_term;
        }
    }
    free(r); free(dz); free(dth);
}

/*
 * Assemble and solve the variational streamfunction Stokes system:
 *   J[psi] = integral [ 2*eta*eps11^2 + 0.5*eta*(2*eps12)^2 - rho*g*u_z ] dA
 *
 * Inputs:
 *   mode: 0=box, 1=periodic Cartesian, 2=cylindrical annulus
 *   nx, nz: number of grid nodes (for mode=0: nx-1 cells; for mode=1,2: nx cells periodic)
 *   s_nodes[nx]: horizontal arc-length coordinates [m]
 *   z_nodes[nz]: depth coordinates [m], z_nodes[0]=0, z_nodes[nz-1]=D
 *   L_domain: periodic circumference [m] (used for mode=1,2)
 *   Rs: outer surface radius [m] (used for mode=2)
 *   g_acc: gravitational acceleration [m/s^2]
 *   eta_cell[ncx * (nz-1)]: viscosity at cell centers [Pa s]
 *   eta_node[nx * nz]: viscosity at interior nodes [Pa s]
 *   rho_cell[ncx * (nz-1)]: density at cell centers [kg/m^3]
 *   rhs_node_extra[nx * nz]: optional extra nodal RHS (for manufactured-solution benchmarks; NULL if unused)
 *   op_bc_mask[nx]: if != 0, enforces Dirichlet psi(i, 1) = op_bc_psi1[i] (mode=0)
 *   op_bc_psi1[nx]: prescribed psi(i, 1) values [m^2/s]
 *
 * Outputs:
 *   psi_out[nx * nz]: solved streamfunction at nodes [m^2/s]
 *   ux_cell[ncx * (nz-1)]: horizontal (or theta) velocity at cell centers [m/s]
 *   uz_cell[ncx * (nz-1)]: downward vertical (or -r) velocity at cell centers [m/s]
 *   eII_cell[ncx * (nz-1)]: second strain-rate invariant at cell centers [1/s]
 *   eII_node[nx * nz]: second strain-rate invariant at interior nodes [1/s]
 *
 * Returns LAPACK info (0 = success).
 */
int stokes_solve(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain, double Rs, double g_acc,
    const double *eta_cell, const double *eta_node, const double *rho_cell,
    const double *rhs_node_extra,
    const int *op_bc_mask, const double *op_bc_psi1,
    double *psi_out, double *ux_cell, double *uz_cell,
    double *eII_cell, double *eII_node
) {
    const int mz = nz - 2;
    const int ncx = (mode == 0) ? (nx - 1) : nx;
    const int ncz = nz - 1;
    const int ndof = (mode == 0) ? ((nx - 2) * mz) : (nx * mz);
    const int kd = (mode == 0) ? (2 * mz + 1) : (4 * mz + 1);
    const int ldab = kd + 1;

    double *ab = (double *)calloc((size_t)ldab * (size_t)ndof, sizeof(double));
    double *rhs = (double *)calloc((size_t)ndof, sizeof(double));
    double *ds = (double *)malloc((size_t)ncx * sizeof(double));
    double *dz = (double *)malloc((size_t)ncz * sizeof(double));
    double *r_node = (double *)malloc((size_t)nz * sizeof(double));

    /* Dirichlet mask and value on interior DOFs (for exact elimination of psi(i,1) = U*dz0) */
    unsigned char *is_dir = (unsigned char *)calloc((size_t)ndof, 1);
    double *dir_val = (double *)calloc((size_t)ndof, sizeof(double));
    if (op_bc_mask && op_bc_psi1) {
        for (int i = 0; i < nx; ++i) {
            if (op_bc_mask[i]) {
                int idx = dof_index(i, 1, nx, nz, mode);
                if (idx >= 0) {
                    is_dir[idx] = 1;
                    dir_val[idx] = op_bc_psi1[i];
                }
            }
        }
    }

    for (int j = 0; j < nz; ++j) r_node[j] = Rs - z_nodes[j];
    for (int j = 0; j < ncz; ++j) dz[j] = z_nodes[j + 1] - z_nodes[j];
    for (int i = 0; i < ncx; ++i) {
        if (i < nx - 1) ds[i] = s_nodes[i + 1] - s_nodes[i];
        else ds[i] = s_nodes[0] + L_domain - s_nodes[nx - 1];
    }

    /* 1. Cell contributions: normal strain rate eps11 (4 corners) + buoyancy RHS */
    for (int i = 0; i < ncx; ++i) {
        int ip = (mode == 0) ? (i + 1) : ((i + 1) % nx);
        double dsi = ds[i];
        double dthi = dsi / Rs;
        for (int j = 0; j < ncz; ++j) {
            int cidx = i * ncz + j;
            double dzj = dz[j];
            double etac = eta_cell[cidx];
            double rhoc = rho_cell[cidx];
            double dA, c_top, c_bot;
            if (mode == 2) {
                double rj = r_node[j];
                double rjp = r_node[j + 1];
                double rmid = 0.5 * (rj + rjp);
                dA = rmid * dzj * dthi;
                /* eps_rr = -(1/dzj) * [ (psi_{ip,jp} - psi_{i,jp})/(rjp*dthi) - (psi_{ip,j} - psi_{i,j})/(rj*dthi) ] */
                c_top = 1.0 / (dzj * rj * dthi);
                c_bot = -1.0 / (dzj * rjp * dthi);
            } else {
                dA = dsi * dzj;
                /* eps_xx = ((psi_{ip,jp} - psi_{i,jp}) - (psi_{ip,j} - psi_{i,j})) / (dsi * dzj) */
                double inv = 1.0 / (dsi * dzj);
                c_top = -inv;
                c_bot = inv;
            }
            /* Corner DOFs: (i,j), (ip,j), (i,j+1), (ip,j+1) */
            int dofs[4] = {
                dof_index(i, j, nx, nz, mode),
                dof_index(ip, j, nx, nz, mode),
                dof_index(i, j + 1, nx, nz, mode),
                dof_index(ip, j + 1, nx, nz, mode)
            };
            double b[4] = { -c_top, +c_top, -c_bot, +c_bot };
            double w = 4.0 * etac * dA;

            /* Accumulate w * b * b^T with exact Dirichlet elimination */
            for (int a = 0; a < 4; ++a) {
                int da = dofs[a];
                if (da < 0) continue;
                double wa = w * b[a];
                if (!is_dir[da]) {
                    for (int bb = 0; bb < 4; ++bb) {
                        int db = dofs[bb];
                        if (db < 0) continue;
                        if (is_dir[db]) {
                            rhs[da] -= wa * b[bb] * dir_val[db];
                        } else if (da <= db) {
                            add_sym_band(ab, ldab, kd, da, db, wa * b[bb]);
                        }
                    }
                }
            }

            /* Buoyancy RHS: +integral rho * g * u_z dA
             * For both Cartesian (u_z = -dpsi/dx) and Annulus (u_z = -(1/r) dpsi/dtheta, dA = r dr dtheta):
             * +rho*g*u_z*dA = -0.5 * rho * g * dzj * [ (psi_{ip,j}-psi_{i,j}) + (psi_{ip,jp}-psi_{i,jp}) ]
             */
            double bf = 0.5 * rhoc * g_acc * dzj;
            double fcoef[4] = { +bf, -bf, +bf, -bf };
            for (int a = 0; a < 4; ++a) {
                int da = dofs[a];
                if (da >= 0 && !is_dir[da]) {
                    rhs[da] += fcoef[a];
                }
            }
        }
    }

    /* 2. Interior-node contributions: shear strain rate 2*eps12 (5-point stencil) */
    int i_start = (mode == 0) ? 1 : 0;
    int i_end = (mode == 0) ? (nx - 1) : nx;
    for (int i = i_start; i < i_end; ++i) {
        int im = (mode == 0) ? (i - 1) : ((i == 0) ? (nx - 1) : (i - 1));
        int ip = (mode == 0) ? (i + 1) : ((i == nx - 1) ? 0 : (i + 1));
        double dsm = ds[im];
        double dsp = ds[i];
        double dsbar = 0.5 * (dsm + dsp);
        double dthm = dsm / Rs;
        double dthp = dsp / Rs;
        double dthbar = 0.5 * (dthm + dthp);

        for (int j = 1; j < nz - 1; ++j) {
            double dzm = dz[j - 1];
            double dzp = dz[j];
            double dzbar = 0.5 * (dzm + dzp);
            double etan = eta_node[i * nz + j];
            double dA;
            /* Stencil order: (i,j), (i,j-1), (i,j+1), (im,j), (ip,j) */
            int dofs[5] = {
                dof_index(i, j, nx, nz, mode),
                dof_index(i, j - 1, nx, nz, mode),
                dof_index(i, j + 1, nx, nz, mode),
                dof_index(im, j, nx, nz, mode),
                dof_index(ip, j, nx, nz, mode)
            };
            double b[5];
            if (mode == 2) {
                double rj = r_node[j];
                double rm = 0.5 * (r_node[j - 1] + rj);
                double rp = 0.5 * (rj + r_node[j + 1]);
                double rbar = 0.5 * (rm + rp);
                dA = rbar * dzbar * dthbar;
                double km = rj / (dzbar * rm * dzm);
                double kp = rj / (dzbar * rp * dzp);
                double am = 1.0 / (rj * rj * dthbar * dthm);
                double ap = 1.0 / (rj * rj * dthbar * dthp);
                /* 2*eps_rt = (rj/dzbar)*( (psi_j - psi_{j+1})/(rp*dzp) - (psi_{j-1} - psi_j)/(rm*dzm) )
                 *          + (1/(rj^2*dthbar))*( (psi_{ip}-psi_i)/dthp - (psi_i-psi_{im})/dthm ) */
                b[0] = (kp + km) - (ap + am);
                b[1] = -km;
                b[2] = -kp;
                b[3] = +am;
                b[4] = +ap;
            } else {
                dA = dsbar * dzbar;
                double km = 1.0 / (dzbar * dzm);
                double kp = 1.0 / (dzbar * dzp);
                double am = 1.0 / (dsbar * dsm);
                double ap = 1.0 / (dsbar * dsp);
                /* 2*eps_xz = d^2psi/dz^2 - d^2psi/dx^2 */
                b[0] = -(kp + km) + (ap + am);
                b[1] = +km;
                b[2] = +kp;
                b[3] = -am;
                b[4] = -ap;
            }

            double w = etan * dA;
            for (int a = 0; a < 5; ++a) {
                int da = dofs[a];
                if (da < 0) continue;
                double wa = w * b[a];
                if (!is_dir[da]) {
                    for (int bb = 0; bb < 5; ++bb) {
                        int db = dofs[bb];
                        if (db < 0) continue;
                        if (is_dir[db]) {
                            rhs[da] -= wa * b[bb] * dir_val[db];
                        } else if (da <= db) {
                            add_sym_band(ab, ldab, kd, da, db, wa * b[bb]);
                        }
                    }
                }
            }

            /* Optional manufactured-solution nodal forcing (integrated over dual cell dA) */
            if (rhs_node_extra) {
                int d0 = dofs[0];
                if (d0 >= 0 && !is_dir[d0]) {
                    rhs[d0] += rhs_node_extra[i * nz + j] * dA;
                }
            }
        }
    }

    /* 3. Set identity rows for Dirichlet DOFs */
    double diag_scale = 0.0;
    for (int d = 0; d < ndof; ++d) {
        if (!is_dir[d]) {
            double v = ab[(size_t)d * (size_t)ldab + (size_t)kd];
            if (v > diag_scale) diag_scale = v;
        }
    }
    if (diag_scale <= 0.0) diag_scale = 1.0;
    for (int d = 0; d < ndof; ++d) {
        if (is_dir[d]) {
            ab[(size_t)d * (size_t)ldab + (size_t)kd] = diag_scale;
            rhs[d] = diag_scale * dir_val[d];
        }
    }

    /* 4. Solve SPD banded system with single-thread LAPACK dpbtrf + dpbtrs */
    char uplo = 'U';
    int n_lap = ndof;
    int kd_lap = kd;
    int ldab_lap = ldab;
    int nrhs = 1;
    int info = 0;
    dpbtrf_(&uplo, &n_lap, &kd_lap, ab, &ldab_lap, &info);
    if (info == 0) {
        dpbtrs_(&uplo, &n_lap, &kd_lap, &nrhs, ab, &ldab_lap, rhs, &n_lap, &info);
    }

    /* 5. Unpack psi_out */
    memset(psi_out, 0, (size_t)nx * (size_t)nz * sizeof(double));
    if (info == 0) {
        for (int i = 0; i < nx; ++i) {
            for (int j = 1; j < nz - 1; ++j) {
                int idx = dof_index(i, j, nx, nz, mode);
                if (idx >= 0) psi_out[i * nz + j] = rhs[idx];
            }
        }
    }

    /* 6. Compute cell velocities (ux, uz) and nodal/cell strain rates */
    double *eps11_c = (double *)calloc((size_t)ncx * (size_t)ncz, sizeof(double));
    double *eps12_n = (double *)calloc((size_t)nx * (size_t)nz, sizeof(double));

    for (int i = 0; i < ncx; ++i) {
        int ip = (mode == 0) ? (i + 1) : ((i + 1) % nx);
        double dsi = ds[i];
        double dthi = dsi / Rs;
        for (int j = 0; j < ncz; ++j) {
            int cidx = i * ncz + j;
            double dzj = dz[j];
            double p00 = psi_out[i * nz + j];
            double p10 = psi_out[ip * nz + j];
            double p01 = psi_out[i * nz + (j + 1)];
            double p11 = psi_out[ip * nz + (j + 1)];
            if (mode == 2) {
                double rj = r_node[j];
                double rjp = r_node[j + 1];
                double rmid = 0.5 * (rj + rjp);
                /* u_theta = +dpsi/dz, u_z = -u_r = -(1/r) dpsi/dtheta */
                ux_cell[cidx] = 0.5 * ((p01 - p00) + (p11 - p10)) / dzj;
                uz_cell[cidx] = -0.5 * ((p10 - p00) / rj + (p11 - p01) / rjp) / dthi;
                (void)rmid;
                eps11_c[cidx] = -(1.0 / dzj) * ((p11 - p01) / (rjp * dthi) - (p10 - p00) / (rj * dthi));
            } else {
                ux_cell[cidx] = 0.5 * ((p01 - p00) + (p11 - p10)) / dzj;
                uz_cell[cidx] = -0.5 * ((p10 - p00) + (p11 - p01)) / dsi;
                eps11_c[cidx] = ((p11 - p01) - (p10 - p00)) / (dsi * dzj);
            }
        }
    }

    for (int i = i_start; i < i_end; ++i) {
        int im = (mode == 0) ? (i - 1) : ((i == 0) ? (nx - 1) : (i - 1));
        int ip = (mode == 0) ? (i + 1) : ((i == nx - 1) ? 0 : (i + 1));
        double dsm = ds[im], dsp = ds[i], dsbar = 0.5 * (dsm + dsp);
        double dthm = dsm / Rs, dthp = dsp / Rs, dthbar = 0.5 * (dthm + dthp);
        for (int j = 1; j < nz - 1; ++j) {
            double dzm = dz[j - 1], dzp = dz[j], dzbar = 0.5 * (dzm + dzp);
            double two_e12;
            if (mode == 2) {
                double rj = r_node[j];
                double rm = 0.5 * (r_node[j - 1] + rj);
                double rp = 0.5 * (rj + r_node[j + 1]);
                double fm = (psi_out[i * nz + (j - 1)] - psi_out[i * nz + j]) / (rm * dzm);
                double fp = (psi_out[i * nz + j] - psi_out[i * nz + (j + 1)]) / (rp * dzp);
                two_e12 = (rj / dzbar) * (fp - fm) +
                          (1.0 / (rj * rj * dthbar)) *
                          ((psi_out[ip * nz + j] - psi_out[i * nz + j]) / dthp -
                           (psi_out[i * nz + j] - psi_out[im * nz + j]) / dthm);
            } else {
                double d2z = (1.0 / dzbar) * ((psi_out[i * nz + (j + 1)] - psi_out[i * nz + j]) / dzp -
                                              (psi_out[i * nz + j] - psi_out[i * nz + (j - 1)]) / dzm);
                double d2x = (1.0 / dsbar) * ((psi_out[ip * nz + j] - psi_out[i * nz + j]) / dsp -
                                              (psi_out[i * nz + j] - psi_out[im * nz + j]) / dsm);
                two_e12 = d2z - d2x;
            }
            eps12_n[i * nz + j] = 0.5 * two_e12;
        }
    }

    /* Second strain-rate invariant eII = sqrt(eps11^2 + eps12^2) at cells and interior nodes */
    if (eII_cell) {
        for (int i = 0; i < ncx; ++i) {
            int ip = (mode == 0) ? (i + 1) : ((i + 1) % nx);
            for (int j = 0; j < ncz; ++j) {
                int cidx = i * ncz + j;
                double e11 = eps11_c[cidx];
                double e12 = 0.25 * (eps12_n[i * nz + j] + eps12_n[ip * nz + j] +
                                     eps12_n[i * nz + (j + 1)] + eps12_n[ip * nz + (j + 1)]);
                eII_cell[cidx] = sqrt(e11 * e11 + e12 * e12);
            }
        }
    }
    if (eII_node) {
        memset(eII_node, 0, (size_t)nx * (size_t)nz * sizeof(double));
        for (int i = i_start; i < i_end; ++i) {
            int im = (mode == 0) ? (i - 1) : ((i == 0) ? (nx - 1) : (i - 1));
            for (int j = 1; j < nz - 1; ++j) {
                double e12 = eps12_n[i * nz + j];
                double e11 = 0.25 * (eps11_c[im * ncz + (j - 1)] + eps11_c[i * ncz + (j - 1)] +
                                     eps11_c[im * ncz + j] + eps11_c[i * ncz + j]);
                eII_node[i * nz + j] = sqrt(e11 * e11 + e12 * e12);
            }
        }
    }

    free(ab); free(rhs); free(ds); free(dz); free(r_node);
    free(is_dir); free(dir_val); free(eps11_c); free(eps12_n);
    return info;
}

/*
 * Conservative finite-volume implicit backward-Euler thermal diffusion on cell centers:
 *   (T_new - T_old) / dt = kappa * div(grad T_new)
 * Boundary conditions:
 *   z = 0 (top): Dirichlet T = T_surf (0 C)
 *   z = D (CMB): insulating dT/dz = 0
 *   sidewalls: insulating (mode=0) or periodic (mode=1,2)
 *   mode=2 includes cylindrical metric r = Rs - z in radial and angular fluxes.
 */
int diffuse_temperature_implicit(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain, double Rs,
    double kappa, double dt, double T_surf,
    const double *T_old, double *T_new
) {
    const int ncx = (mode == 0) ? (nx - 1) : nx;
    const int ncz = nz - 1;
    const int N = ncx * ncz;
    const int kd = (mode == 0) ? ncz : (2 * ncz);
    const int ldab = kd + 1;

    double *ab = (double *)calloc((size_t)ldab * (size_t)N, sizeof(double));
    double *rhs = (double *)calloc((size_t)N, sizeof(double));
    double *ds = (double *)malloc((size_t)ncx * sizeof(double));
    double *dz = (double *)malloc((size_t)ncz * sizeof(double));
    double *zc = (double *)malloc((size_t)ncz * sizeof(double));
    double *rc = (double *)malloc((size_t)ncz * sizeof(double));
    double *r_node = (double *)malloc((size_t)nz * sizeof(double));

    for (int j = 0; j < nz; ++j) r_node[j] = Rs - z_nodes[j];
    for (int j = 0; j < ncz; ++j) {
        dz[j] = z_nodes[j + 1] - z_nodes[j];
        zc[j] = 0.5 * (z_nodes[j] + z_nodes[j + 1]);
        rc[j] = Rs - zc[j];
    }
    for (int i = 0; i < ncx; ++i) {
        if (i < nx - 1) ds[i] = s_nodes[i + 1] - s_nodes[i];
        else ds[i] = s_nodes[0] + L_domain - s_nodes[nx - 1];
    }

    for (int i = 0; i < ncx; ++i) {
        int col = (mode == 0) ? i : col_rank_periodic(i, ncx);
        double dsi = ds[i];
        double dthi = dsi / Rs;
        for (int j = 0; j < ncz; ++j) {
            int row = col * ncz + j;
            double dzj = dz[j];
            double vol = (mode == 2) ? (rc[j] * dzj * dthi) : (dsi * dzj);
            double mass = vol / dt;
            add_sym_band(ab, ldab, kd, row, row, mass);
            rhs[row] += mass * T_old[i * ncz + j];

            /* Top boundary (j == 0): Dirichlet T_surf at z = 0 */
            if (j == 0) {
                double dist = 0.5 * dzj;
                double area = (mode == 2) ? (Rs * dthi) : dsi;
                double cond = kappa * area / dist;
                add_sym_band(ab, ldab, kd, row, row, cond);
                rhs[row] += cond * T_surf;
            }
            /* Vertical face between j and j+1 */
            if (j < ncz - 1) {
                double dist = zc[j + 1] - zc[j];
                double area = (mode == 2) ? (r_node[j + 1] * dthi) : dsi;
                double cond = kappa * area / dist;
                int row_p = col * ncz + (j + 1);
                add_sym_band(ab, ldab, kd, row, row, cond);
                add_sym_band(ab, ldab, kd, row_p, row_p, cond);
                add_sym_band(ab, ldab, kd, row, row_p, -cond);
            }
            /* Horizontal face between i and i+1 */
            if (mode != 0 || i < ncx - 1) {
                int ip = (i + 1) % ncx;
                int col_p = (mode == 0) ? ip : col_rank_periodic(ip, ncx);
                int row_p = col_p * ncz + j;
                double dist_s = 0.5 * (ds[i] + ds[ip]);
                double cond;
                if (mode == 2) {
                    /* Flux = kappa * (1/r) * dT/dtheta * dz */
                    double dist_th = dist_s / Rs;
                    cond = kappa * dzj / (rc[j] * dist_th);
                } else {
                    cond = kappa * dzj / dist_s;
                }
                add_sym_band(ab, ldab, kd, row, row, cond);
                add_sym_band(ab, ldab, kd, row_p, row_p, cond);
                add_sym_band(ab, ldab, kd, row, row_p, -cond);
            }
        }
    }

    char uplo = 'U';
    int n_lap = N, kd_lap = kd, ldab_lap = ldab, nrhs = 1, info = 0;
    dpbtrf_(&uplo, &n_lap, &kd_lap, ab, &ldab_lap, &info);
    if (info == 0) {
        dpbtrs_(&uplo, &n_lap, &kd_lap, &nrhs, ab, &ldab_lap, rhs, &n_lap, &info);
        for (int i = 0; i < ncx; ++i) {
            int col = (mode == 0) ? i : col_rank_periodic(i, ncx);
            for (int j = 0; j < ncz; ++j) {
                T_new[i * ncz + j] = rhs[col * ncz + j];
            }
        }
    }

    free(ab); free(rhs); free(ds); free(dz); free(zc); free(rc); free(r_node);
    return info;
}

/* Binary search cell index k such that nodes[k] <= x < nodes[k+1] */
static inline int find_cell(const double *nodes, int n_cells, double x) {
    if (x <= nodes[0]) return 0;
    if (x >= nodes[n_cells]) return n_cells - 1;
    int lo = 0, hi = n_cells - 1;
    while (lo < hi) {
        int mid = (lo + hi + 1) >> 1;
        if (nodes[mid] <= x) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

/* Wrap periodic s into [s0, s0 + L) */
static inline double wrap_s(double s, double s0, double L) {
    double x = s - s0;
    x -= L * floor(x / L);
    if (x >= L) x -= L;
    if (x < 0.0) x += L;
    return s0 + x;
}

/*
 * Bilinear interpolation of nodal field psi -> (u_s_adv, u_z) at arbitrary point (s, z).
 * Uses exact cell-edge finite differences of psi so velocity is C0-continuous across cells
 * and preserves incompressibility cleanly during RK2 advection.
 */
static inline void interp_vel_from_psi(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double s0, double L, double Rs,
    const double *psi,
    double s, double z,
    double *ds_dt, double *dz_dt
) {
    int ncx = (mode == 0) ? (nx - 1) : nx;
    int ncz = nz - 1;
    if (mode != 0) s = wrap_s(s, s0, L);
    else {
        if (s < s_nodes[0]) s = s_nodes[0];
        if (s > s_nodes[nx - 1]) s = s_nodes[nx - 1];
    }
    if (z < z_nodes[0]) z = z_nodes[0];
    if (z > z_nodes[nz - 1]) z = z_nodes[nz - 1];

    /* Find cell i (note for periodic, last cell wraps from s_nodes[nx-1] to s0+L) */
    int i;
    double si, dsi;
    if (mode != 0 && s >= s_nodes[nx - 1]) {
        i = nx - 1;
        si = s_nodes[nx - 1];
        dsi = s0 + L - si;
    } else {
        i = find_cell(s_nodes, nx - 1, s);
        si = s_nodes[i];
        dsi = s_nodes[i + 1] - si;
    }
    int ip = (mode == 0) ? (i + 1) : ((i + 1) % nx);
    int j = find_cell(z_nodes, ncz, z);
    double dzj = z_nodes[j + 1] - z_nodes[j];
    double fx = (s - si) / dsi;
    double fz = (z - z_nodes[j]) / dzj;
    if (fx < 0.0) fx = 0.0; else if (fx > 1.0) fx = 1.0;
    if (fz < 0.0) fz = 0.0; else if (fz > 1.0) fz = 1.0;

    double p00 = psi[i * nz + j];
    double p10 = psi[ip * nz + j];
    double p01 = psi[i * nz + (j + 1)];
    double p11 = psi[ip * nz + (j + 1)];

    /* Bilinear streamfunction derivatives:
     * dpsi/dz = ((1-fx)*(p01-p00) + fx*(p11-p10)) / dzj
     * dpsi/ds = ((1-fz)*(p10-p00) + fz*(p11-p01)) / dsi
     */
    double dpsi_dz = ((1.0 - fx) * (p01 - p00) + fx * (p11 - p10)) / dzj;
    double dpsi_ds = ((1.0 - fz) * (p10 - p00) + fz * (p11 - p01)) / dsi;

    if (mode == 2) {
        double r = Rs - z;
        if (r < Rs - z_nodes[nz - 1]) r = Rs - z_nodes[nz - 1];
        /* u_theta = dpsi/dz => ds/dt = Rs * dtheta/dt = (Rs / r) * u_theta */
        /* u_z = -u_r = -(1/r) * dpsi/dtheta = -(Rs / r) * dpsi/ds */
        *ds_dt = (Rs / r) * dpsi_dz;
        *dz_dt = -(Rs / r) * dpsi_ds;
    } else {
        *ds_dt = dpsi_dz;
        *dz_dt = -dpsi_ds;
    }
    (void)ncx;
}

/* RK2 marker advection using streamfunction-derived velocity */
void advect_markers_rk2(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain, double Rs,
    const double *psi,
    int nm, double *ms, double *mz, double dt
) {
    double s0 = s_nodes[0];
    double s_max = s_nodes[nx - 1];
    double z_max = z_nodes[nz - 1];
    for (int m = 0; m < nm; ++m) {
        double s1 = ms[m], z1 = mz[m];
        double vs1, vz1, vs2, vz2;
        interp_vel_from_psi(mode, nx, nz, s_nodes, z_nodes, s0, L_domain, Rs, psi, s1, z1, &vs1, &vz1);
        double sm = s1 + 0.5 * dt * vs1;
        double zm = z1 + 0.5 * dt * vz1;
        if (mode != 0) sm = wrap_s(sm, s0, L_domain);
        else { if (sm < s0) sm = s0; if (sm > s_max) sm = s_max; }
        if (zm < 0.0) zm = 0.0;
        if (zm > z_max) zm = z_max;

        interp_vel_from_psi(mode, nx, nz, s_nodes, z_nodes, s0, L_domain, Rs, psi, sm, zm, &vs2, &vz2);
        double s2 = s1 + dt * vs2;
        double z2 = z1 + dt * vz2;
        if (mode != 0) s2 = wrap_s(s2, s0, L_domain);
        else {
            if (s2 < s0 + 1.0) s2 = s0 + 1.0;
            if (s2 > s_max - 1.0) s2 = s_max - 1.0;
        }
        if (z2 < 1.0) z2 = 1.0;
        if (z2 > z_max - 1.0) z2 = z_max - 1.0;
        ms[m] = s2;
        mz[m] = z2;
    }
}

/*
 * Interpolate marker properties (T, mat_id) to cell centers using bilinear weights
 * relative to cell centers (with cell-count fallback for sparse cells).
 * mat_id: 0=mantle, 1=oceanic crust (weak interface), 2=OP lithosphere, 3=far-field lid
 */
void markers_to_cells(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain,
    int nm, const double *ms, const double *mz, const double *mT, const int *mmat,
    double *T_cell, double *f_crust, double *f_op, double *f_ff, int *cnt_cell
) {
    int ncx = (mode == 0) ? (nx - 1) : nx;
    int ncz = nz - 1;
    int ntot = ncx * ncz;
    double s0 = s_nodes[0];

    double *wsum = (double *)calloc((size_t)ntot, sizeof(double));
    double *Tsum = (double *)calloc((size_t)ntot, sizeof(double));
    double *csum = (double *)calloc((size_t)ntot, sizeof(double));
    double *osum = (double *)calloc((size_t)ntot, sizeof(double));
    double *fsum = (double *)calloc((size_t)ntot, sizeof(double));
    memset(cnt_cell, 0, (size_t)ntot * sizeof(int));

    for (int m = 0; m < nm; ++m) {
        double s = ms[m], z = mz[m];
        if (mode != 0) s = wrap_s(s, s0, L_domain);
        int i;
        if (mode != 0 && s >= s_nodes[nx - 1]) i = nx - 1;
        else i = find_cell(s_nodes, nx - 1, s);
        int j = find_cell(z_nodes, ncz, z);
        int cidx = i * ncz + j;
        cnt_cell[cidx] += 1;
        /* Cell-local average (sharp, non-diffusive for thin crust & steep T gradients) */
        wsum[cidx] += 1.0;
        Tsum[cidx] += mT[m];
        int mt = mmat[m];
        if (mt == 1) csum[cidx] += 1.0;
        else if (mt == 2) osum[cidx] += 1.0;
        else if (mt == 3) fsum[cidx] += 1.0;
    }

    for (int c = 0; c < ntot; ++c) {
        if (wsum[c] > 0.0) {
            double inv = 1.0 / wsum[c];
            T_cell[c] = Tsum[c] * inv;
            f_crust[c] = csum[c] * inv;
            f_op[c] = osum[c] * inv;
            f_ff[c] = fsum[c] * inv;
        }
    }

    /* Fill any empty cells from immediate neighbors */
    for (int i = 0; i < ncx; ++i) {
        for (int j = 0; j < ncz; ++j) {
            int c = i * ncz + j;
            if (cnt_cell[c] == 0) {
                double ts = 0.0, cs = 0.0, os = 0.0, fs = 0.0;
                int nb = 0;
                int di[4] = {-1, 1, 0, 0};
                int dj[4] = {0, 0, -1, 1};
                for (int k = 0; k < 4; ++k) {
                    int ii = i + di[k];
                    int jj = j + dj[k];
                    if (jj < 0 || jj >= ncz) continue;
                    if (mode == 0) {
                        if (ii < 0 || ii >= ncx) continue;
                    } else {
                        ii = (ii + ncx) % ncx;
                    }
                    int cn = ii * ncz + jj;
                    if (cnt_cell[cn] > 0) {
                        ts += T_cell[cn]; cs += f_crust[cn]; os += f_op[cn]; fs += f_ff[cn];
                        nb++;
                    }
                }
                if (nb > 0) {
                    T_cell[c] = ts / nb; f_crust[c] = cs / nb; f_op[c] = os / nb; f_ff[c] = fs / nb;
                }
            }
        }
    }

    free(wsum); free(Tsum); free(csum); free(osum); free(fsum);
}

/*
 * Gerya-Yuen (2003) subgrid-diffusion-free marker temperature update:
 * Applies grid temperature increment dT_cell = T_new - T_old bilinearly to markers,
 * with optional subgrid thermal relaxation (d_subgrid in [0,1]).
 */
void update_marker_temperatures(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain, double kappa, double dt, double d_subgrid,
    double T_surf, double T_m,
    const double *T_old, const double *T_new,
    int nm, const double *ms, const double *mz, double *mT
) {
    int ncx = (mode == 0) ? (nx - 1) : nx;
    int ncz = nz - 1;
    double s0 = s_nodes[0];

    double *sc = (double *)malloc((size_t)ncx * sizeof(double));
    double *zc = (double *)malloc((size_t)ncz * sizeof(double));
    double *ds = (double *)malloc((size_t)ncx * sizeof(double));
    double *dz = (double *)malloc((size_t)ncz * sizeof(double));
    for (int i = 0; i < ncx; ++i) {
        double dsi = (i < nx - 1) ? (s_nodes[i + 1] - s_nodes[i]) : (s0 + L_domain - s_nodes[nx - 1]);
        ds[i] = dsi;
        sc[i] = s_nodes[i] + 0.5 * dsi;
    }
    for (int j = 0; j < ncz; ++j) {
        dz[j] = z_nodes[j + 1] - z_nodes[j];
        zc[j] = 0.5 * (z_nodes[j] + z_nodes[j + 1]);
    }

    for (int m = 0; m < nm; ++m) {
        double s = ms[m], z = mz[m];
        if (mode != 0) s = wrap_s(s, s0, L_domain);
        int i;
        if (mode != 0 && s >= s_nodes[nx - 1]) i = nx - 1;
        else i = find_cell(s_nodes, nx - 1, s);
        int j = find_cell(z_nodes, ncz, z);

        /* Bilinear interpolation of dT = T_new - T_old from neighboring cell centers */
        int i0, i1;
        double fx;
        if (s >= sc[i]) {
            i0 = i;
            if (mode == 0 && i == ncx - 1) { i1 = i; fx = 0.0; }
            else {
                i1 = (i + 1) % ncx;
                double dist = 0.5 * (ds[i0] + ds[i1]);
                fx = (s - sc[i0]) / dist;
            }
        } else {
            i1 = i;
            if (mode == 0 && i == 0) { i0 = i; fx = 0.0; }
            else {
                i0 = (i == 0) ? (ncx - 1) : (i - 1);
                double dist = 0.5 * (ds[i0] + ds[i1]);
                double dx = s - sc[i0];
                if (mode != 0 && dx < 0.0) dx += L_domain;
                fx = dx / dist;
            }
        }
        if (fx < 0.0) fx = 0.0; else if (fx > 1.0) fx = 1.0;

        int j0, j1;
        double fz;
        if (z < zc[0]) {
            /* Between top surface T=T_surf and first cell center */
            double dT_bot = (1.0 - fx) * (T_new[i0 * ncz] - T_old[i0 * ncz]) +
                            fx * (T_new[i1 * ncz] - T_old[i1 * ncz]);
            double dT_m = (z / zc[0]) * dT_bot;
            double T_loc_old = (z / zc[0]) * ((1.0 - fx) * T_old[i0 * ncz] + fx * T_old[i1 * ncz]);
            double Tm_val = mT[m];
            if (d_subgrid > 0.0) {
                double tau_d = 1.0 / (kappa * (2.0 / (ds[i] * ds[i]) + 2.0 / (dz[j] * dz[j])));
                double rel = 1.0 - exp(-d_subgrid * dt / tau_d);
                Tm_val += (T_loc_old - Tm_val) * rel;
            }
            Tm_val += dT_m;
            if (Tm_val < T_surf) Tm_val = T_surf;
            if (Tm_val > T_m) Tm_val = T_m;
            mT[m] = Tm_val;
            continue;
        } else if (z >= zc[ncz - 1]) {
            j0 = ncz - 1; j1 = ncz - 1; fz = 0.0;
        } else if (z >= zc[j]) {
            j0 = j; j1 = j + 1; fz = (z - zc[j0]) / (zc[j1] - zc[j0]);
        } else {
            j0 = j - 1; j1 = j; fz = (z - zc[j0]) / (zc[j1] - zc[j0]);
        }
        if (fz < 0.0) fz = 0.0; else if (fz > 1.0) fz = 1.0;

        double w00 = (1.0 - fx) * (1.0 - fz);
        double w10 = fx * (1.0 - fz);
        double w01 = (1.0 - fx) * fz;
        double w11 = fx * fz;

        double dT00 = T_new[i0 * ncz + j0] - T_old[i0 * ncz + j0];
        double dT10 = T_new[i1 * ncz + j0] - T_old[i1 * ncz + j0];
        double dT01 = T_new[i0 * ncz + j1] - T_old[i0 * ncz + j1];
        double dT11 = T_new[i1 * ncz + j1] - T_old[i1 * ncz + j1];
        double dT_m = w00 * dT00 + w10 * dT10 + w01 * dT01 + w11 * dT11;

        double Tm_val = mT[m];
        if (d_subgrid > 0.0) {
            double T_loc_old = w00 * T_old[i0 * ncz + j0] + w10 * T_old[i1 * ncz + j0] +
                               w01 * T_old[i0 * ncz + j1] + w11 * T_old[i1 * ncz + j1];
            double tau_d = 1.0 / (kappa * (2.0 / (ds[i] * ds[i]) + 2.0 / (dz[j] * dz[j])));
            double rel = 1.0 - exp(-d_subgrid * dt / tau_d);
            Tm_val += (T_loc_old - Tm_val) * rel;
        }
        Tm_val += dT_m;
        if (Tm_val < T_surf) Tm_val = T_surf;
        if (Tm_val > T_m) Tm_val = T_m;
        mT[m] = Tm_val;
    }

    free(sc); free(zc); free(ds); free(dz);
}

/*
 * Compute geometric mean of cell viscosities onto interior nodes.
 */
void cell_to_node_eta_geom(int mode, int nx, int nz, const double *eta_cell, double *eta_node) {
    int ncz = nz - 1;
    int i_start = (mode == 0) ? 1 : 0;
    int i_end = (mode == 0) ? (nx - 1) : nx;
    for (int k = 0; k < nx * nz; ++k) eta_node[k] = 1.0;
    for (int i = i_start; i < i_end; ++i) {
        int im = (mode == 0) ? (i - 1) : ((i == 0) ? (nx - 1) : (i - 1));
        for (int j = 1; j < nz - 1; ++j) {
            double l0 = log(eta_cell[im * ncz + (j - 1)]);
            double l1 = log(eta_cell[i * ncz + (j - 1)]);
            double l2 = log(eta_cell[im * ncz + j]);
            double l3 = log(eta_cell[i * ncz + j]);
            eta_node[i * nz + j] = exp(0.25 * (l0 + l1 + l2 + l3));
        }
    }
}

/*
 * Nonlinear Picard yield-stress Stokes solver loop in C.
 * Harmonically combines viscous eta_visc_cell with plastic eta_p = sy / (2 * eII):
 *   eta_eff = 1 / (1/eta_visc + 2*eII/sy), clamped to [eta_min, eta_max].
 * Warm-starts from input eII_cell (if warm_start != 0).
 * Returns number of Picard iterations (>=0), or -info on LAPACK error.
 */
int picard_stokes_solve(
    int mode, int nx, int nz,
    const double *s_nodes, const double *z_nodes,
    double L_domain, double Rs, double g_acc,
    const double *eta_visc_cell, const double *sy_cell, const double *rho_cell,
    double eta_min, double eta_max,
    const int *op_bc_mask, const double *op_bc_psi1,
    int max_iter, double picard_tol, int warm_start,
    double *psi_out, double *ux_cell, double *uz_cell,
    double *eta_eff_cell, double *eII_cell, double *eII_node
) {
    int ncx = (mode == 0) ? (nx - 1) : nx;
    int ncz = nz - 1;
    int ntot = ncx * ncz;
    double *eta_node = (double *)malloc((size_t)nx * (size_t)nz * sizeof(double));
    double *psi_prev = (double *)calloc((size_t)nx * (size_t)nz, sizeof(double));

    /* Initialize effective viscosity */
    for (int c = 0; c < ntot; ++c) {
        double ev = eta_visc_cell[c];
        if (warm_start && eII_cell[c] > 0.0 && sy_cell[c] < 1e11) {
            double inv_eff = 1.0 / ev + (2.0 * eII_cell[c]) / sy_cell[c];
            ev = 1.0 / inv_eff;
        }
        if (ev < eta_min) ev = eta_min;
        if (ev > eta_max) ev = eta_max;
        eta_eff_cell[c] = ev;
    }

    int it_done = 0;
    for (int it = 0; it < max_iter; ++it) {
        cell_to_node_eta_geom(mode, nx, nz, eta_eff_cell, eta_node);
        int info = stokes_solve(mode, nx, nz, s_nodes, z_nodes, L_domain, Rs, g_acc,
                                eta_eff_cell, eta_node, rho_cell, NULL,
                                op_bc_mask, op_bc_psi1,
                                psi_out, ux_cell, uz_cell, eII_cell, eII_node);
        if (info != 0) {
            free(eta_node); free(psi_prev);
            return -info;
        }
        it_done = it + 1;

        /* Update effective viscosity with mild relaxation if needed */
        double rel_psi = 0.0;
        if (it > 0) {
            double num = 0.0, den = 0.0;
            for (int k = 0; k < nx * nz; ++k) {
                double d = psi_out[k] - psi_prev[k];
                num += d * d;
                den += psi_out[k] * psi_out[k];
            }
            rel_psi = (den > 0.0) ? sqrt(num / den) : 0.0;
        }
        memcpy(psi_prev, psi_out, (size_t)nx * (size_t)nz * sizeof(double));

        double max_dlog = 0.0;
        double omega = (it >= 4) ? 0.7 : 1.0;
        for (int c = 0; c < ntot; ++c) {
            double ev = eta_visc_cell[c];
            if (sy_cell[c] < 1e11 && eII_cell[c] > 0.0) {
                double inv_eff = 1.0 / ev + (2.0 * eII_cell[c]) / sy_cell[c];
                ev = 1.0 / inv_eff;
            }
            if (ev < eta_min) ev = eta_min;
            if (ev > eta_max) ev = eta_max;
            double old_e = eta_eff_cell[c];
            double new_e = exp((1.0 - omega) * log(old_e) + omega * log(ev));
            double dl = fabs(log(new_e / old_e));
            if (dl > max_dlog) max_dlog = dl;
            eta_eff_cell[c] = new_e;
        }

        if ((it > 0 && rel_psi < picard_tol) || (it == 0 && warm_start && max_dlog < picard_tol)) {
            break;
        }
    }

    free(eta_node); free(psi_prev);
    return it_done;
}
