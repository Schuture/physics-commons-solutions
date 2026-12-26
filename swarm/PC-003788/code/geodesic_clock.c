/*
 * Coordinate-invariant geodesic-observer, parallel-transported tetrad,
 * and null-ray geodesic-clock extractor for full 3+1 BSSN output (out.bin).
 *
 * Uses 6-point (5th-degree) periodic Lagrange interpolation in space and
 * 6-point (clamped) Lagrange interpolation in time, with ANALYTIC derivatives
 * of the Lagrange basis for metric derivatives d_mu g_{ab} -> Christoffel.
 *
 * Supports:
 *   - NZ = 1 (2D-inhomogeneous, full 3D rays & tetrads) and NZ > 1 (full 3D)
 *   - RK4 integration of timelike geodesics + parallel-transported triad
 *   - RK4 integration of past-directed null rays to invariant affine length R
 *     normalized by -(u_r . k_gamma)|_r = 1
 *   - 2D/3D Newton shooting to locate the emitter geodesic gamma_e passing
 *     through x_e = x_gamma(R), returning u_e^mu and emitter proper time tau_e
 *   - Refuse to save skies with unsuccessful emitter solves
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* The archive used 2*dt_tau for the perturbed member of the difference.
 * An optional same-step Jacobian avoids amplifying the difference in RK4
 * errors by 1/fd_h. This is useful for diagnosing failed shooting. */
static double jacobian_step_factor = 2.0;

static const int SYM4[4][4] = {
    {0, 1, 2, 3},
    {1, 4, 5, 6},
    {2, 5, 7, 8},
    {3, 6, 8, 9}
};

typedef struct {
    int nx, ny, nz, nfields, nt;
    int ntot;
    double L, dx, inv_dx;
    double *times; /* length nt */
    double *g;     /* layout: [it][10][ntot], symmetric 4D metric g00,g01,g02,g03,g11,g12,g13,g22,g23,g33 */
    double *phi;   /* [it][ntot] */
    double *Pi;    /* [it][ntot] */
} Spacetime;

static void free_spacetime(Spacetime *st) {
    free(st->times); free(st->g); free(st->phi); free(st->Pi);
}

static int load_spacetime(const char *path, Spacetime *st) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); return -1; }
    int hdr[5];
    if (fread(hdr, sizeof(int), 5, fp) != 5) { fclose(fp); return -1; }
    st->nx = hdr[0]; st->ny = hdr[1]; st->nz = hdr[2]; st->nfields = hdr[3]; st->nt = hdr[4];
    if (fread(&st->L, sizeof(double), 1, fp) != 1) { fclose(fp); return -1; }
    st->ntot = st->nx * st->ny * st->nz;
    st->dx = st->L / (double)st->nx;
    st->inv_dx = 1.0 / st->dx;

    st->times = (double*)malloc((size_t)st->nt * sizeof(double));
    st->g     = (double*)malloc((size_t)st->nt * 10 * (size_t)st->ntot * sizeof(double));
    st->phi   = (double*)malloc((size_t)st->nt * (size_t)st->ntot * sizeof(double));
    st->Pi    = (double*)malloc((size_t)st->nt * (size_t)st->ntot * sizeof(double));
    if (!st->times || !st->g || !st->phi || !st->Pi) {
        fprintf(stderr, "Out of memory loading %s\n", path);
        fclose(fp); return -1;
    }

    double *buf = (double*)malloc((size_t)st->nfields * (size_t)st->ntot * sizeof(double));
    for (int it = 0; it < st->nt; ++it) {
        if (fread(&st->times[it], sizeof(double), 1, fp) != 1) {
            fprintf(stderr, "Truncated time at it=%d\n", it); fclose(fp); free(buf); return -1;
        }
        if (fread(buf, sizeof(double), (size_t)st->nfields * (size_t)st->ntot, fp)
            != (size_t)st->nfields * (size_t)st->ntot) {
            fprintf(stderr, "Truncated snapshot at it=%d\n", it); fclose(fp); free(buf); return -1;
        }
        const double *chi = buf + 0*st->ntot;
        const double *gt0 = buf + 1*st->ntot;
        const double *gt1 = buf + 2*st->ntot;
        const double *gt2 = buf + 3*st->ntot;
        const double *gt3 = buf + 4*st->ntot;
        const double *gt4 = buf + 5*st->ntot;
        const double *gt5 = buf + 6*st->ntot;
        const double *alp = buf + 14*st->ntot;
        const double *bx  = buf + 15*st->ntot;
        const double *by  = buf + 16*st->ntot;
        const double *bz  = buf + 17*st->ntot;
        const double *ph  = buf + 18*st->ntot;
        const double *pi  = buf + 19*st->ntot;
        double *go = st->g + (size_t)it * 10 * (size_t)st->ntot;
        double *po = st->phi + (size_t)it * (size_t)st->ntot;
        double *io = st->Pi  + (size_t)it * (size_t)st->ntot;
        for (int n = 0; n < st->ntot; ++n) {
            double ichi = 1.0 / chi[n];
            double g11 = ichi*gt0[n], g12 = ichi*gt1[n], g13 = ichi*gt2[n];
            double g22 = ichi*gt3[n], g23 = ichi*gt4[n], g33 = ichi*gt5[n];
            double b0 = bx[n], b1 = by[n], b2 = bz[n];
            double g01 = g11*b0 + g12*b1 + g13*b2;
            double g02 = g12*b0 + g22*b1 + g23*b2;
            double g03 = g13*b0 + g23*b1 + g33*b2;
            double b2norm = b0*g01 + b1*g02 + b2*g03;
            double g00 = -alp[n]*alp[n] + b2norm;
            go[0*st->ntot + n] = g00;
            go[1*st->ntot + n] = g01;
            go[2*st->ntot + n] = g02;
            go[3*st->ntot + n] = g03;
            go[4*st->ntot + n] = g11;
            go[5*st->ntot + n] = g12;
            go[6*st->ntot + n] = g13;
            go[7*st->ntot + n] = g22;
            go[8*st->ntot + n] = g23;
            go[9*st->ntot + n] = g33;
            po[n] = ph[n];
            io[n] = pi[n];
        }
    }
    free(buf);
    fclose(fp);
    return 0;
}

/* 6-point uniform Lagrange weights and derivatives for u in [i0, i0+5] */
static inline void lag6_weights(double s, double w[6], double dw[6]) {
    /* nodes at k = 0,1,2,3,4,5; s = x - x0 (typically in [2,3]) */
    static const double inv_denom[6] = {
        -1.0/120.0, 1.0/24.0, -1.0/12.0, 1.0/12.0, -1.0/24.0, 1.0/120.0
    };
    double d[6];
    for (int k = 0; k < 6; ++k) d[k] = s - (double)k;
    for (int k = 0; k < 6; ++k) {
        double p = 1.0, dp = 0.0;
        for (int j = 0; j < 6; ++j) {
            if (j == k) continue;
            dp = dp * d[j] + p;
            p *= d[j];
        }
        w[k]  = p * inv_denom[k];
        dw[k] = dp * inv_denom[k];
    }
}

/* General 6-point (or nt-point if nt < 6) non-uniform Lagrange weights for time */
static inline int lag_t_weights(const Spacetime *st, double t, int *i0_out, double w[6], double dw[6]) {
    int nt = st->nt;
    int ord = (nt >= 6) ? 6 : nt;
    /* Find bracket index */
    int lo = 0, hi = nt - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (st->times[mid] <= t) lo = mid; else hi = mid;
    }
    int i0 = lo - (ord/2 - 1);
    if (i0 < 0) i0 = 0;
    if (i0 + ord > nt) i0 = nt - ord;
    *i0_out = i0;
    double x[6];
    for (int k = 0; k < ord; ++k) x[k] = st->times[i0 + k];
    for (int k = 0; k < ord; ++k) {
        double denom = 1.0, p = 1.0, dp = 0.0;
        for (int j = 0; j < ord; ++j) {
            if (j == k) continue;
            denom *= (x[k] - x[j]);
            double diff = t - x[j];
            dp = dp * diff + p;
            p *= diff;
        }
        w[k]  = p / denom;
        dw[k] = dp / denom;
    }
    return ord;
}

static inline int pmod(int a, int n) {
    int r = a % n;
    return (r < 0) ? r + n : r;
}

/* Evaluate metric g_{ab} (10 comps) and derivatives dg[mu][10] = d_mu g_{ab} at X = (t,x,y,z) */
static void eval_metric_and_dg(const Spacetime *st, const double X[4], double g10[10], double dg[4][10]) {
    int i0t;
    double wt[6], dwt[6];
    int ot = lag_t_weights(st, X[0], &i0t, wt, dwt);

    double sx = X[1] * st->inv_dx;
    int ix_fl = (int)floor(sx);
    int i0x = ix_fl - 2;
    double wx[6], dwx[6];
    lag6_weights(sx - (double)i0x, wx, dwx);
    for (int k = 0; k < 6; ++k) dwx[k] *= st->inv_dx;

    double sy = X[2] * st->inv_dx;
    int iy_fl = (int)floor(sy);
    int i0y = iy_fl - 2;
    double wy[6], dwy[6];
    lag6_weights(sy - (double)i0y, wy, dwy);
    for (int k = 0; k < 6; ++k) dwy[k] *= st->inv_dx;

    int oz = (st->nz > 1) ? 6 : 1;
    int i0z = 0;
    double wz[6] = {1,0,0,0,0,0}, dwz[6] = {0,0,0,0,0,0};
    if (st->nz > 1) {
        double sz = X[3] * st->inv_dx;
        int iz_fl = (int)floor(sz);
        i0z = iz_fl - 2;
        lag6_weights(sz - (double)i0z, wz, dwz);
        for (int k = 0; k < 6; ++k) dwz[k] *= st->inv_dx;
    }

    int ix_idx[6], iy_idx[6], iz_idx[6];
    for (int k = 0; k < 6; ++k) {
        ix_idx[k] = pmod(i0x + k, st->nx);
        iy_idx[k] = pmod(i0y + k, st->ny);
        iz_idx[k] = (st->nz > 1) ? pmod(i0z + k, st->nz) : 0;
    }

    for (int c = 0; c < 10; ++c) { g10[c] = 0.0; dg[0][c] = dg[1][c] = dg[2][c] = dg[3][c] = 0.0; }

    /* Factorized separable contraction for speed! */
    for (int kt = 0; kt < ot; ++kt) {
        double wtt = wt[kt], dwtt = dwt[kt];
        const double *gt_base = st->g + (size_t)(i0t + kt) * 10 * (size_t)st->ntot;
        for (int c = 0; c < 10; ++c) {
            const double *fc = gt_base + (size_t)c * (size_t)st->ntot;
            double acc = 0.0, acc_x = 0.0, acc_y = 0.0, acc_z = 0.0;
            for (int kx = 0; kx < 6; ++kx) {
                int rx = ix_idx[kx] * st->ny;
                double wxx = wx[kx], dwxx = dwx[kx];
                double ay = 0.0, ay_y = 0.0, ay_z = 0.0;
                for (int ky = 0; ky < 6; ++ky) {
                    int ry = (rx + iy_idx[ky]) * st->nz;
                    double wyy = wy[ky], dwyy = dwy[ky];
                    double az = 0.0, az_z = 0.0;
                    if (oz == 1) {
                        az = fc[ry];
                    } else {
                        for (int kz = 0; kz < 6; ++kz) {
                            double v = fc[ry + iz_idx[kz]];
                            az   += wz[kz]  * v;
                            az_z += dwz[kz] * v;
                        }
                    }
                    ay   += wyy  * az;
                    ay_y += dwyy * az;
                    ay_z += wyy  * az_z;
                }
                acc   += wxx  * ay;
                acc_x += dwxx * ay;
                acc_y += wxx  * ay_y;
                acc_z += wxx  * ay_z;
            }
            g10[c]   += wtt  * acc;
            dg[0][c] += dwtt * acc;
            dg[1][c] += wtt  * acc_x;
            dg[2][c] += wtt  * acc_y;
            dg[3][c] += wtt  * acc_z;
        }
    }
}

static void eval_metric(const Spacetime *st, const double X[4], double g10[10]) {
    double dg[4][10];
    eval_metric_and_dg(st, X, g10, dg);
}

/* Invert 4x4 symmetric matrix using Gauss-Jordan with partial pivoting */
static int inv4(const double A_in[4][4], double inv[4][4]) {
    double A[4][8];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            A[i][j] = A_in[i][j];
            A[i][j+4] = (i == j) ? 1.0 : 0.0;
        }
    for (int c = 0; c < 4; ++c) {
        int piv = c;
        double mx = fabs(A[c][c]);
        for (int r = c+1; r < 4; ++r)
            if (fabs(A[r][c]) > mx) { mx = fabs(A[r][c]); piv = r; }
        if (mx < 1e-18) return -1;
        if (piv != c)
            for (int j = 0; j < 8; ++j) { double tmp = A[c][j]; A[c][j] = A[piv][j]; A[piv][j] = tmp; }
        double id = 1.0 / A[c][c];
        for (int j = 0; j < 8; ++j) A[c][j] *= id;
        for (int r = 0; r < 4; ++r) {
            if (r == c) continue;
            double f = A[r][c];
            for (int j = 0; j < 8; ++j) A[r][j] -= f * A[c][j];
        }
    }
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            inv[i][j] = A[i][j+4];
    return 0;
}

static void g10_to_mat(const double g10[10], double g[4][4]) {
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            g[i][j] = g10[SYM4[i][j]];
}

static void christoffel4(const Spacetime *st, const double X[4], double Gam[4][4][4], double g[4][4], double ginv[4][4]) {
    double g10[10], dg10[4][10];
    eval_metric_and_dg(st, X, g10, dg10);
    g10_to_mat(g10, g);
    inv4(g, ginv);
    double dg[4][4][4];
    for (int c = 0; c < 4; ++c)
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
                dg[c][a][b] = dg10[c][SYM4[a][b]];
    for (int m = 0; m < 4; ++m)
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b) {
                double s = 0.0;
                for (int d = 0; d < 4; ++d)
                    s += ginv[m][d] * (dg[a][d][b] + dg[b][a][d] - dg[d][a][b]);
                Gam[m][a][b] = 0.5 * s;
            }
}

/* Unit future-directed normal to initial slice t = t0 */
static void initial_normal(const Spacetime *st, const double X[4], double u[4]) {
    double g10[10], g[4][4], ginv[4][4];
    eval_metric(st, X, g10);
    g10_to_mat(g10, g);
    inv4(g, ginv);
    double alpha = 1.0 / sqrt(-ginv[0][0]);
    for (int m = 0; m < 4; ++m) u[m] = -alpha * ginv[m][0];
}

/* Gram-Schmidt orthonormal spatial triad {e1, e2, e3} orthogonal to u (with g(u,u)=-1) */
static void init_triad(const double g[4][4], const double u[4], double e[3][4]) {
    double basis[3][4] = {{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    for (int a = 0; a < 3; ++a) {
        double v[4];
        for (int m = 0; m < 4; ++m) v[m] = basis[a][m];
        /* remove u component: v += (g(v,u)) u */
        double vu = 0.0;
        for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) vu += v[m]*g[m][n]*u[n];
        for (int m = 0; m < 4; ++m) v[m] += vu * u[m];
        /* remove previous e_b */
        for (int b = 0; b < a; ++b) {
            double vb = 0.0;
            for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) vb += v[m]*g[m][n]*e[b][n];
            for (int m = 0; m < 4; ++m) v[m] -= vb * e[b][m];
        }
        double norm2 = 0.0;
        for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) norm2 += v[m]*g[m][n]*v[n];
        double inrm = 1.0 / sqrt(norm2);
        for (int m = 0; m < 4; ++m) e[a][m] = v[m] * inrm;
    }
}

static inline double dot4(const double g[4][4], const double a[4], const double b[4]) {
    double s = 0.0;
    for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) s += g[m][n]*a[m]*b[n];
    return s;
}

/* Integrate geodesic + parallel-transported triad: state size 20 = X(4), u(4), e1(4), e2(4), e3(4) */
static void geo_tetrad_rhs(const Spacetime *st, const double y[20], double dy[20]) {
    double Gam[4][4][4], g[4][4], ginv[4][4];
    christoffel4(st, y, Gam, g, ginv);
    for (int m = 0; m < 4; ++m) dy[m] = y[4+m];
    for (int m = 0; m < 4; ++m) {
        double a = 0.0;
        for (int p = 0; p < 4; ++p) for (int q = 0; q < 4; ++q) a -= Gam[m][p][q]*y[4+p]*y[4+q];
        dy[4+m] = a;
    }
    for (int k = 0; k < 3; ++k) {
        for (int m = 0; m < 4; ++m) {
            double s = 0.0;
            for (int p = 0; p < 4; ++p) for (int q = 0; q < 4; ++q) s -= Gam[m][p][q]*y[4+p]*y[8+4*k+q];
            dy[8+4*k+m] = s;
        }
    }
}

/* Integrate geodesic only (state size 8 = X(4), V(4)) */
static void geo_rhs(const Spacetime *st, const double y[8], double dy[8]) {
    double Gam[4][4][4], g[4][4], ginv[4][4];
    christoffel4(st, y, Gam, g, ginv);
    for (int m = 0; m < 4; ++m) dy[m] = y[4+m];
    for (int m = 0; m < 4; ++m) {
        double a = 0.0;
        for (int p = 0; p < 4; ++p) for (int q = 0; q < 4; ++q) a -= Gam[m][p][q]*y[4+p]*y[4+q];
        dy[4+m] = a;
    }
}

/* Integrate observer from (t0, X0) with u0 = n_{Sigma_i} to exact proper time tau_end (fixed dt_tau) */
static void evolve_observer_tetrad(const Spacetime *st, const double X0[3], double tau_end, double dt_tau,
                                   double X_out[4], double u_out[4], double e_out[3][4], double *err_ortho) {
    double y[20];
    y[0] = st->times[0]; y[1] = X0[0]; y[2] = X0[1]; y[3] = X0[2];
    initial_normal(st, y, y+4);
    double g10[10], g[4][4];
    eval_metric(st, y, g10);
    g10_to_mat(g10, g);
    double e0[3][4];
    init_triad(g, y+4, e0);
    for (int k = 0; k < 3; ++k) for (int m = 0; m < 4; ++m) y[8+4*k+m] = e0[k][m];

    int nsteps = (int)ceil(tau_end / dt_tau);
    double h = tau_end / (double)nsteps;
    double k1[20], k2[20], k3[20], k4[20], yt[20];
    for (int s = 0; s < nsteps; ++s) {
        geo_tetrad_rhs(st, y, k1);
        for (int m = 0; m < 20; ++m) yt[m] = y[m] + 0.5*h*k1[m];
        geo_tetrad_rhs(st, yt, k2);
        for (int m = 0; m < 20; ++m) yt[m] = y[m] + 0.5*h*k2[m];
        geo_tetrad_rhs(st, yt, k3);
        for (int m = 0; m < 20; ++m) yt[m] = y[m] + h*k3[m];
        geo_tetrad_rhs(st, yt, k4);
        for (int m = 0; m < 20; ++m) y[m] += (h/6.0)*(k1[m] + 2.0*k2[m] + 2.0*k3[m] + k4[m]);
    }
    for (int m = 0; m < 4; ++m) { X_out[m] = y[m]; u_out[m] = y[4+m]; }
    for (int k = 0; k < 3; ++k) for (int m = 0; m < 4; ++m) e_out[k][m] = y[8+4*k+m];

    eval_metric(st, X_out, g10);
    g10_to_mat(g10, g);
    double em = fabs(dot4(g, u_out, u_out) + 1.0);
    for (int a = 0; a < 3; ++a) {
        double v = fabs(dot4(g, u_out, e_out[a])); if (v > em) em = v;
        for (int b = a; b < 3; ++b) {
            double t = fabs(dot4(g, e_out[a], e_out[b]) - ((a==b)?1.0:0.0));
            if (t > em) em = t;
        }
    }
    *err_ortho = em;
}

/* Integrate observer from (t0, X0) with u0 = n_{Sigma_i} until coordinate time reaches t_target! */
static void evolve_observer_to_t(const Spacetime *st, const double X0[3], double t_target, double dt_tau,
                                 double X_out[4], double u_out[4], double *tau_out) {
    double y[8];
    y[0] = st->times[0]; y[1] = X0[0]; y[2] = X0[1]; y[3] = X0[2];
    initial_normal(st, y, y+4);
    double tau = 0.0;
    double k1[8], k2[8], k3[8], k4[8], yt[8];
    while (y[0] < t_target - 1e-13) {
        double h = dt_tau;
        /* estimate step to land near t_target */
        geo_rhs(st, y, k1);
        double h_est = (t_target - y[0]) / k1[0];
        if (h_est < h) h = h_est;
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k1[m];
        geo_rhs(st, yt, k2);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k2[m];
        geo_rhs(st, yt, k3);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + h*k3[m];
        geo_rhs(st, yt, k4);
        for (int m = 0; m < 8; ++m) y[m] += (h/6.0)*(k1[m] + 2.0*k2[m] + 2.0*k3[m] + k4[m]);
        tau += h;
        if (fabs(t_target - y[0]) < 1e-12) break;
        if (tau > 1000.0) break;
    }
    /* One final Newton polish on tau to hit y[0] == t_target accurately */
    for (int p = 0; p < 3; ++p) {
        if (fabs(t_target - y[0]) < 1e-12) break;
        geo_rhs(st, y, k1);
        double h = (t_target - y[0]) / k1[0];
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k1[m];
        geo_rhs(st, yt, k2);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k2[m];
        geo_rhs(st, yt, k3);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + h*k3[m];
        geo_rhs(st, yt, k4);
        for (int m = 0; m < 8; ++m) y[m] += (h/6.0)*(k1[m] + 2.0*k2[m] + 2.0*k3[m] + k4[m]);
        tau += h;
    }
    for (int m = 0; m < 4; ++m) { X_out[m] = y[m]; u_out[m] = y[4+m]; }
    *tau_out = tau;
}

static inline double pwrap_diff(double a, double b, double L) {
    double d = a - b;
    d -= L * floor(d / L + 0.5);
    return d;
}

/* Solve for the physical emitter observer X_init in Sigma_i that passes through event X_e = (t_e, x_e, y_e, z_e) */
static int find_emitter_velocity(const Spacetime *st, const double X_e[4], const double X_seed[3],
                                 double dt_tau, double u_e[4], double *tau_e, double X_init_out[3],
                                 double *res_out, double *detJ_out) {
    int dim = (st->nz > 1) ? 3 : 2;
    double X_i[3] = {X_seed[0], X_seed[1], (st->nz > 1) ? X_seed[2] : 0.0};
    double fd_h = 1e-4;
    double Xe_cur[4], ue_cur[4], te_cur;
    double res = 1e30, detJ = 1.0;

    for (int it = 0; it < 12; ++it) {
        evolve_observer_to_t(st, X_i, X_e[0], dt_tau, Xe_cur, ue_cur, &te_cur);
        double F[3] = {0,0,0};
        res = 0.0;
        for (int a = 0; a < dim; ++a) {
            F[a] = pwrap_diff(Xe_cur[1+a], X_e[1+a], st->L);
            res += F[a]*F[a];
        }
        res = sqrt(res);
        if (res < 1e-9) {
            for (int m = 0; m < 4; ++m) u_e[m] = ue_cur[m];
            *tau_e = te_cur;
            for (int a = 0; a < 3; ++a) X_init_out[a] = X_i[a];
            *res_out = res;
            *detJ_out = detJ;
            return 0;
        }
        double J[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
        for (int b = 0; b < dim; ++b) {
            double Xp[3] = {X_i[0], X_i[1], X_i[2]};
            Xp[b] += fd_h;
            double Xep[4], uep[4], tep;
            evolve_observer_to_t(st, Xp, X_e[0], dt_tau*jacobian_step_factor, Xep, uep, &tep);
            for (int a = 0; a < dim; ++a)
                J[a][b] = pwrap_diff(Xep[1+a], Xe_cur[1+a], st->L) / fd_h;
        }
        double dx_sol[3] = {0,0,0};
        if (dim == 2) {
            detJ = J[0][0]*J[1][1] - J[0][1]*J[1][0];
            if (fabs(detJ) < 1e-12) return -1;
            dx_sol[0] = -( J[1][1]*F[0] - J[0][1]*F[1]) / detJ;
            dx_sol[1] = -(-J[1][0]*F[0] + J[0][0]*F[1]) / detJ;
        } else {
            double c00 = J[1][1]*J[2][2] - J[1][2]*J[2][1];
            double c01 = J[1][2]*J[2][0] - J[1][0]*J[2][2];
            double c02 = J[1][0]*J[2][1] - J[1][1]*J[2][0];
            detJ = J[0][0]*c00 + J[0][1]*c01 + J[0][2]*c02;
            if (fabs(detJ) < 1e-12) return -1;
            double c10 = J[0][2]*J[2][1] - J[0][1]*J[2][2];
            double c11 = J[0][0]*J[2][2] - J[0][2]*J[2][0];
            double c12 = J[0][1]*J[2][0] - J[0][0]*J[2][1];
            double c20 = J[0][1]*J[1][2] - J[0][2]*J[1][1];
            double c21 = J[0][2]*J[1][0] - J[0][0]*J[1][2];
            double c22 = J[0][0]*J[1][1] - J[0][1]*J[1][0];
            dx_sol[0] = -(c00*F[0] + c10*F[1] + c20*F[2]) / detJ;
            dx_sol[1] = -(c01*F[0] + c11*F[1] + c21*F[2]) / detJ;
            dx_sol[2] = -(c02*F[0] + c12*F[1] + c22*F[2]) / detJ;
        }
        for (int a = 0; a < dim; ++a) X_i[a] += dx_sol[a];
    }
    for (int m = 0; m < 4; ++m) u_e[m] = ue_cur[m];
    *tau_e = te_cur;
    for (int a = 0; a < 3; ++a) X_init_out[a] = X_i[a];
    *res_out = res;
    *detJ_out = detJ;
    return (res < 1e-6) ? 0 : -2;
}

/* Integrate past-directed null geodesic from X_r with initial tangent kb = -u_r + n^i e_i for affine length R */
static void trace_null_ray(const Spacetime *st, const double X_r[4], const double kb0[4],
                           double R, double dlam, double X_e[4], double kb_e[4], double *null_err) {
    double y[8];
    for (int m = 0; m < 4; ++m) { y[m] = X_r[m]; y[4+m] = kb0[m]; }
    int nsteps = (int)ceil(R / dlam);
    double h = R / (double)nsteps;
    double k1[8], k2[8], k3[8], k4[8], yt[8];
    for (int s = 0; s < nsteps; ++s) {
        geo_rhs(st, y, k1);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k1[m];
        geo_rhs(st, yt, k2);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + 0.5*h*k2[m];
        geo_rhs(st, yt, k3);
        for (int m = 0; m < 8; ++m) yt[m] = y[m] + h*k3[m];
        geo_rhs(st, yt, k4);
        for (int m = 0; m < 8; ++m) y[m] += (h/6.0)*(k1[m] + 2.0*k2[m] + 2.0*k3[m] + k4[m]);
    }
    for (int m = 0; m < 4; ++m) { X_e[m] = y[m]; kb_e[m] = y[4+m]; }
    double g10[10], g[4][4];
    eval_metric(st, X_e, g10);
    g10_to_mat(g10, g);
    *null_err = fabs(dot4(g, kb_e, kb_e));
}

/* Gauss-Legendre nodes/weights on [-1, 1] using Newton's method */
static void gauss_legendre(int n, double *x, double *w) {
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 20; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0*j - 1.0)*z*p2 - (j - 1.0)*p3) / j;
            }
            pp = n * (z*p1 - p2) / (z*z - 1.0);
            double z1 = z; z = z1 - p1/pp;
            if (fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n-1-i] = z;
        w[i] = w[n-1-i] = 2.0 / ((1.0 - z*z)*pp*pp);
    }
}

/* Mode:
 *   geodesic_clock out.bin sky out_sky.bin tau_r R n_obs_x n_obs_y n_obs_z nmu nphi dt_tau dlam
 *   geodesic_clock out.bin single X0 Y0 Z0 tau_r R nmu nphi dt_tau dlam
 * Writes binary: header (int n_ox, n_oy, n_oz, nmu, nphi; double L, tau_r, R),
 *   max_err_ortho, max_null_err, max_shoot_res, min_detJ,
 *   mu[nmu], wmu[nmu], phi[nphi],
 *   z[n_ox*n_oy*n_oz * nmu * nphi], tau_e[...], tr_x[nobs*4], tr_u[nobs*4].
 */
int main(int argc, char **argv) {
    const char *same_step = getenv("PC_CONSISTENT_SHOOT");
    if (same_step && strcmp(same_step,"1") == 0) jacobian_step_factor = 1.0;
    if (argc < 3 || ((strcmp(argv[2], "sky") != 0 || argc != 13) &&
                     (strcmp(argv[2], "single") != 0 || argc != 12))) {
        fprintf(stderr, "Usage: %s out.bin sky out_sky.bin tau_r R nox noy noz nmu nphi dt_tau dlam\n", argv[0]);
        return 1;
    }
    Spacetime st;
    if (load_spacetime(argv[1], &st) != 0) return 1;
    fprintf(stderr, "Loaded %s: N=(%d,%d,%d) nt=%d t=[%.4f, %.4f] L=%.4f\n",
            argv[1], st.nx, st.ny, st.nz, st.nt, st.times[0], st.times[st.nt-1], st.L);

    if (strcmp(argv[2], "sky") == 0) {
        const char *outpath = argv[3];
        double tau_r  = atof(argv[4]);
        double R      = atof(argv[5]);
        int nox       = atoi(argv[6]);
        int noy       = atoi(argv[7]);
        int noz       = atoi(argv[8]);
        int nmu       = atoi(argv[9]);
        int nphi      = atoi(argv[10]);
        double dt_tau = atof(argv[11]);
        double dlam   = atof(argv[12]);

        double *mus = (double*)malloc((size_t)nmu * sizeof(double));
        double *wmu = (double*)malloc((size_t)nmu * sizeof(double));
        gauss_legendre(nmu, mus, wmu);
        double *phis = (double*)malloc((size_t)nphi * sizeof(double));
        for (int ip = 0; ip < nphi; ++ip) phis[ip] = 2.0 * M_PI * ip / (double)nphi;

        int nobs = nox * noy * noz;
        int nsky = nmu * nphi;
        double *zmap   = (double*)calloc((size_t)nobs * nsky, sizeof(double));
        double *te_map = (double*)calloc((size_t)nobs * nsky, sizeof(double));
        double *tr_x   = (double*)calloc((size_t)nobs * 4, sizeof(double));
        double *tr_u   = (double*)calloc((size_t)nobs * 4, sizeof(double));

        double max_ortho = 0.0, max_null = 0.0, max_shoot = 0.0, min_detJ = 1e30;
        int nfail = 0;

        #pragma omp parallel for collapse(2) schedule(dynamic) reduction(max:max_ortho,max_null,max_shoot) reduction(min:min_detJ) reduction(+:nfail)
        for (int ix = 0; ix < nox; ++ix) {
            for (int iy = 0; iy < noy; ++iy) {
                for (int iz = 0; iz < noz; ++iz) {
                    int io = (ix * noy + iy) * noz + iz;
                    double X0[3] = {
                        st.L * (double)ix / (double)nox,
                        st.L * (double)iy / (double)noy,
                        (noz > 1) ? st.L * (double)iz / (double)noz : 0.0
                    };
                    double X_r[4], u_r[4], e_r[3][4], eo;
                    evolve_observer_tetrad(&st, X0, tau_r, dt_tau, X_r, u_r, e_r, &eo);
                    if (eo > max_ortho) max_ortho = eo;
                    for (int m = 0; m < 4; ++m) { tr_x[4*io+m] = X_r[m]; tr_u[4*io+m] = u_r[m]; }

                    double g10r[10], gr[4][4];
                    eval_metric(&st, X_r, g10r); g10_to_mat(g10r, gr);

                    for (int im = 0; im < nmu; ++im) {
                        double mu = mus[im];
                        double st_th = sqrt(1.0 - mu*mu);
                        for (int ip = 0; ip < nphi; ++ip) {
                            double ph = phis[ip];
                            double nh[3] = {st_th*cos(ph), st_th*sin(ph), mu};
                            double kb0[4];
                            for (int m = 0; m < 4; ++m)
                                kb0[m] = -u_r[m] + nh[0]*e_r[0][m] + nh[1]*e_r[1][m] + nh[2]*e_r[2][m];
                            double X_e[4], kb_e[4], nerr;
                            trace_null_ray(&st, X_r, kb0, R, dlam, X_e, kb_e, &nerr);
                            if (nerr > max_null) max_null = nerr;

                            double X_seed[3] = {X_e[1], X_e[2], (st.nz > 1) ? X_e[3] : 0.0};
                            double u_e[4], tau_e, Xi_found[3], sres, detJ;
                            int rc = find_emitter_velocity(&st, X_e, X_seed, dt_tau, u_e, &tau_e, Xi_found, &sres, &detJ);
                            if (rc != 0 || !isfinite(sres) || !isfinite(detJ) ||
                                !isfinite(nerr) || !isfinite(eo) || !isfinite(tau_e) ||
                                X_e[0] < st.times[0] || X_r[0] > st.times[st.nt-1]) {
                                nfail++;
                                continue;
                            }
                            if (sres > max_shoot) max_shoot = sres;
                            if (detJ < min_detJ) min_detJ = detJ;

                            double g10e[10], ge[4][4];
                            eval_metric(&st, X_e, g10e); g10_to_mat(g10e, ge);
                            /* kb is past-directed (-k_gamma), so -(u.k_gamma) = +(u.kb) > 0 */
                            double om_r = dot4(gr, u_r, kb0);
                            double om_e = dot4(ge, u_e, kb_e);
                            double zval = (om_e / om_r) - 1.0;
                            if (!isfinite(zval)) { nfail++; continue; }
                            zmap[io * nsky + im * nphi + ip] = zval;
                            te_map[io * nsky + im * nphi + ip] = tau_e;
                        }
                    }
                }
            }
        }
        fprintf(stderr, "Sky done: nobs=%d nsky=%d max_ortho=%.2e max_null=%.2e max_shoot=%.2e min_detJ=%.4f nfail=%d\n",
                nobs, nsky, max_ortho, max_null, max_shoot, min_detJ, nfail);

        if (nfail != 0) {
            fprintf(stderr, "Invalid or missing rays. No sky written. Try PC_CONSISTENT_SHOOT=1 or smaller steps.\n");
            free(mus); free(wmu); free(phis); free(zmap); free(te_map); free(tr_x); free(tr_u);
            free_spacetime(&st);
            return 2;
        }
        FILE *fo = fopen(outpath, "wb");
        if (!fo) { perror(outpath); return 1; }
        int ih[5] = {nox, noy, noz, nmu, nphi};
        double dh[3] = {st.L, tau_r, R};
        double dstat[4] = {max_ortho, max_null, max_shoot, min_detJ};
        fwrite(ih, sizeof(int), 5, fo);
        fwrite(dh, sizeof(double), 3, fo);
        fwrite(dstat, sizeof(double), 4, fo);
        fwrite(mus, sizeof(double), (size_t)nmu, fo);
        fwrite(wmu, sizeof(double), (size_t)nmu, fo);
        fwrite(phis, sizeof(double), (size_t)nphi, fo);
        fwrite(zmap, sizeof(double), (size_t)nobs * nsky, fo);
        fwrite(te_map, sizeof(double), (size_t)nobs * nsky, fo);
        fwrite(tr_x, sizeof(double), (size_t)nobs * 4, fo);
        fwrite(tr_u, sizeof(double), (size_t)nobs * 4, fo);
        fclose(fo);
        free(mus); free(wmu); free(phis); free(zmap); free(te_map); free(tr_x); free(tr_u);
    } else if (strcmp(argv[2], "single") == 0) {
        /* Test single ray at (X0,Y0,Z0), tau_r, R, (mu, phi) */
        double X0[3] = {atof(argv[3]), atof(argv[4]), atof(argv[5])};
        double tau_r = atof(argv[6]), R = atof(argv[7]);
        double mu = atof(argv[8]), ph = atof(argv[9]);
        double dt_tau = atof(argv[10]), dlam = atof(argv[11]);
        double X_r[4], u_r[4], e_r[3][4], eo;
        evolve_observer_tetrad(&st, X0, tau_r, dt_tau, X_r, u_r, e_r, &eo);
        double g10r[10], gr[4][4];
        eval_metric(&st, X_r, g10r); g10_to_mat(g10r, gr);
        double st_th = sqrt(1.0 - mu*mu);
        double nh[3] = {st_th*cos(ph), st_th*sin(ph), mu};
        double kb0[4];
        for (int m = 0; m < 4; ++m)
            kb0[m] = -u_r[m] + nh[0]*e_r[0][m] + nh[1]*e_r[1][m] + nh[2]*e_r[2][m];
        double X_e[4], kb_e[4], nerr;
        trace_null_ray(&st, X_r, kb0, R, dlam, X_e, kb_e, &nerr);
        double X_seed[3] = {X_e[1], X_e[2], (st.nz > 1) ? X_e[3] : 0.0};
        double u_e[4], tau_e, Xi_found[3], sres, detJ;
        if (find_emitter_velocity(&st, X_e, X_seed, dt_tau, u_e, &tau_e, Xi_found, &sres, &detJ)) {
            fprintf(stderr, "Emitter solve failed.\n");
            free_spacetime(&st);
            return 2;
        }
        double g10e[10], ge[4][4];
        eval_metric(&st, X_e, g10e); g10_to_mat(g10e, ge);
        double om_r = dot4(gr, u_r, kb0);
        double om_e = dot4(ge, u_e, kb_e);
        double zval = (om_e / om_r) - 1.0;
        printf("X_r = [%.8f %.8f %.8f %.8f]  tau_r=%.6f\n", X_r[0], X_r[1], X_r[2], X_r[3], tau_r);
        printf("X_e = [%.8f %.8f %.8f %.8f]  tau_e=%.8f  Xi_e=[%.8f %.8f %.8f]\n",
               X_e[0], X_e[1], X_e[2], X_e[3], tau_e, Xi_found[0], Xi_found[1], Xi_found[2]);
        printf("z = %.12e  ortho=%.2e  null=%.2e  shoot=%.2e  detJ=%.6f\n", zval, eo, nerr, sres, detJ);
    }

    free_spacetime(&st);
    return 0;
}
