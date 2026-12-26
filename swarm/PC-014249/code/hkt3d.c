/*
 * hkt3d.c -- Lagrangian variational ideal-MHD equilibrium solver for the
 * 3D line-tied Hahm-Kulsrud-Taylor (HKT) slab (arXiv:1705.03390, Zhou et al. 2018).
 *
 * Minimizes Newcomb's Lagrangian potential energy in RMHD (z = z0, B0z = 1):
 *   V[xi] = int [ p0(x0)/(gamma-1) * J^(1-gamma) + (bx^2 + by^2 + 1)/(2*J) ] dx0 dy0 dz0
 * where x = x0 + xi_x, y = y0 + xi_y, z = z0,
 *   J  = xx*yy - xy*yx,
 *   bx = B0y * xy + xz,  by = B0y * yy + yz,
 *   B0y = x0,  p0 = p_base - 0.5 * x0^2,  gamma = 5/3 (p_base = 0.1).
 *
 * Discretization: conforming 5-tetrahedron alternating-parity P1 finite elements
 * on a structured tensor-product grid, strongly graded near x0=0, y0=0, and z0=0,L.
 * Slab-constant B0y = x0m and p0m = p_base - 0.5*x0m^2 ensures exact discrete
 * equilibrium at delta=0.
 *
 * Optional exact-incompressibility penalty: + 0.5 * lambda_inc * (J - 1)^2
 * (lambda_inc = 0 recovers the exact pressure-supported benchmark of PC-014249).
 *
 * Optimizer: diagonally-preconditioned L-BFGS with strict min(J_e) > 0 feasibility
 * backtracking line search (mesh inversion is strictly impossible).
 *
 * Supports:
 *   quarter domain: x0 in [0, a], y0 in [-0.5, 0.5] periodic, z0 in [0, L/2]
 *                   using exact symmetries S1 (pi-rot about z) and S2 (pi-rot about x at z=L/2).
 *   full domain:    x0 in [-a, a], y0 in [-0.5, 0.5] periodic, z0 in [0, L].
 *
 * Compile: gcc -O3 -march=native -fopenmp hkt3d.c -lm -o hkt3d
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical parameters (default: PC-014249 / Zhou et al. 2018) */
typedef struct {
    double a;           /* 0.25 */
    double k;           /* 2*pi */
    double delta;       /* 0.05 */
    double L;           /* slab length */
    double p_base;      /* 0.1 */
    double gamma;       /* 5/3 */
    double lambda_inc;  /* 0 for pressure-supported benchmark */
    double sx;          /* sinh packing parameter for x0 */
    double sy;          /* sinh packing parameter for y0 */
    double sz;          /* packing parameter near z0=0,L (0 = uniform) */
    int nx, ny, nz;     /* intervals in x (on [0,a] if quarter else [-a,a]), y (on [-0.5,0.5]), z (on [0,L/2] if quarter else [0,L]) */
    int full_domain;    /* 0 = quarter domain (S1+S2), 1 = full domain */
    int max_iter;
    int m_lbfgs;
    double gtol;
    int n_threads;
} Params;

typedef struct {
    int nx, ny, nz;     /* cell counts */
    int nxp, nyp, nzp;  /* node counts: nx+1, ny (periodic), nz+1 */
    int nnodes;
    int n_dofs;
    double *x0, *y0, *z0;
    double *x_wall_sin; /* sin(pi*z0/L) for each m */
    int full_domain;
    double a, k, delta, L, p_base, gamma, lambda_inc;

    /* Tet storage: 5 tets per brick */
    long ntets;
    int *tet_v;         /* [ntets * 4] node indices */
    double *tet_c;      /* [ntets * 12] (cx, cy, cz) for 4 vertices */
    double *tet_vol;    /* [ntets] */
    double *tet_b;      /* [ntets] B0y slab-midpoint */
    double *tet_p0;     /* [ntets] p0 slab-midpoint */

    /* Node classification & DOF mapping */
    /* dof_type[node*2 + comp]:
     *  >= 0: independent DOF index
     *   -1 : fixed to 0
     *   -2 : wall x-coord slave (x_wall = +- (a - delta*cos(k*y)*sin(pi*z0/L)))
     *   -3 : symmetry slave of partner_node with sign partner_sign
     */
    int *dof_map;       /* [nnodes * 2] */
    int *partner_node;  /* [nnodes] */
    int *partner_sx;    /* [nnodes] */
    int *partner_sy;    /* [nnodes] */
    int *node_wall;     /* [nnodes]: 0 interior, +1 at x0=+a, -1 at x0=-a */
    int *dof_node;      /* [n_dofs] inverse map */
    int *dof_comp;      /* [n_dofs] 0 or 1 */
    /* Symmetry partner accumulation list for fast transpose */
    int *sym_src;
    int *sym_dst;
    int *sym_sgn;
    int n_sym;
} Mesh;

static inline int nidx(const Mesh *m, int i, int j, int k) {
    int jj = ((j % m->ny) + m->ny) % m->ny;
    return (i * m->ny + jj) * m->nzp + k;
}

/* Smooth sinh packing: maps s in [0, 1] -> [0, 1] concentrating near 0 */
static double pack_01(double s, double beta) {
    if (beta <= 1e-12) return s;
    return sinh(beta * s) / sinh(beta);
}

/* Periodic packing on [-0.5, 0.5] concentrating near 0: s in [0, 1] -> [-0.5, 0.5] */
static double pack_per(double s, double beta) {
    /* s = 0 -> -0.5, s = 0.5 -> 0, s = 1 -> +0.5 */
    if (beta <= 1e-12) return s - 0.5;
    double u = 2.0 * s - 1.0; /* in [-1, 1] */
    return 0.5 * sinh(beta * u) / sinh(beta);
}

/* Packing on [0, 1] concentrating near 0 (and 1 if both_ends=1) */
static double pack_z(double s, double beta, int both_ends) {
    if (beta <= 1e-12) return s;
    if (!both_ends) {
        return sinh(beta * s) / sinh(beta);
    } else {
        if (s <= 0.5) return 0.5 * sinh(beta * 2.0 * s) / sinh(beta);
        return 1.0 - 0.5 * sinh(beta * 2.0 * (1.0 - s)) / sinh(beta);
    }
}

/* Compute geometry of a single tetrahedron given 4 vertex reference coords */
static int build_tet(const double p[4][3], double c[12], double *vol_out) {
    double e1[3], e2[3], e3[3];
    for (int d = 0; d < 3; d++) {
        e1[d] = p[1][d] - p[0][d];
        e2[d] = p[2][d] - p[0][d];
        e3[d] = p[3][d] - p[0][d];
    }
    /* det [e1, e2, e3] */
    double det = e1[0] * (e2[1]*e3[2] - e2[2]*e3[1])
               - e1[1] * (e2[0]*e3[2] - e2[2]*e3[0])
               + e1[2] * (e2[0]*e3[1] - e2[1]*e3[0]);
    if (det <= 0.0) return 0;
    double inv_det = 1.0 / det;
    /* Rows of E^{-1} are gradients of phi_1, phi_2, phi_3; grad phi_0 = -sum */
    double g1[3] = {
        (e2[1]*e3[2] - e2[2]*e3[1]) * inv_det,
        (e2[2]*e3[0] - e2[0]*e3[2]) * inv_det,
        (e2[0]*e3[1] - e2[1]*e3[0]) * inv_det
    };
    double g2[3] = {
        (e3[1]*e1[2] - e3[2]*e1[1]) * inv_det,
        (e3[2]*e1[0] - e3[0]*e1[2]) * inv_det,
        (e3[0]*e1[1] - e3[1]*e1[0]) * inv_det
    };
    double g3[3] = {
        (e1[1]*e2[2] - e1[2]*e2[1]) * inv_det,
        (e1[2]*e2[0] - e1[0]*e2[2]) * inv_det,
        (e1[0]*e2[1] - e1[1]*e2[0]) * inv_det
    };
    double g0[3] = { -(g1[0]+g2[0]+g3[0]), -(g1[1]+g2[1]+g3[1]), -(g1[2]+g2[2]+g3[2]) };
    for (int d = 0; d < 3; d++) {
        c[0*3 + d] = g0[d];
        c[1*3 + d] = g1[d];
        c[2*3 + d] = g2[d];
        c[3*3 + d] = g3[d];
    }
    *vol_out = det / 6.0;
    return 1;
}

static Mesh *create_mesh(const Params *P) {
    Mesh *m = (Mesh *)calloc(1, sizeof(Mesh));
    m->nx = P->nx;
    m->ny = P->ny;
    m->nz = P->nz;
    m->nxp = P->nx + 1;
    m->nyp = P->ny;
    m->nzp = P->nz + 1;
    m->nnodes = m->nxp * m->nyp * m->nzp;
    m->full_domain = P->full_domain;
    m->a = P->a; m->k = P->k; m->delta = P->delta; m->L = P->L;
    m->p_base = P->p_base; m->gamma = P->gamma; m->lambda_inc = P->lambda_inc;

    if (!P->full_domain && (P->ny % 2 != 0)) {
        fprintf(stderr, "ERROR: ny must be even for quarter-domain symmetry!\n");
        exit(1);
    }
    if (P->full_domain && (P->nx % 2 != 0)) {
        fprintf(stderr, "ERROR: nx should be even for full-domain symmetric grid!\n");
        exit(1);
    }

    double *xv = (double *)malloc(m->nxp * sizeof(double));
    double *yv = (double *)malloc(m->nyp * sizeof(double));
    double *zv = (double *)malloc(m->nzp * sizeof(double));
    m->x_wall_sin = (double *)malloc(m->nzp * sizeof(double));

    if (!P->full_domain) {
        for (int i = 0; i <= m->nx; i++)
            xv[i] = P->a * pack_01((double)i / m->nx, P->sx);
        for (int kk = 0; kk <= m->nz; kk++) {
            zv[kk] = (0.5 * P->L) * pack_z((double)kk / m->nz, P->sz, 0);
            m->x_wall_sin[kk] = sin(M_PI * zv[kk] / P->L);
        }
    } else {
        int nh = m->nx / 2;
        for (int i = 0; i <= m->nx; i++) {
            if (i <= nh) xv[i] = -P->a * pack_01((double)(nh - i) / nh, P->sx);
            else         xv[i] =  P->a * pack_01((double)(i - nh) / nh, P->sx);
        }
        for (int kk = 0; kk <= m->nz; kk++) {
            zv[kk] = P->L * pack_z((double)kk / m->nz, P->sz, 1);
            m->x_wall_sin[kk] = sin(M_PI * zv[kk] / P->L);
        }
    }
    for (int j = 0; j < m->ny; j++)
        yv[j] = pack_per((double)j / m->ny, P->sy);

    m->x0 = (double *)malloc(m->nnodes * sizeof(double));
    m->y0 = (double *)malloc(m->nnodes * sizeof(double));
    m->z0 = (double *)malloc(m->nnodes * sizeof(double));
    for (int i = 0; i <= m->nx; i++)
        for (int j = 0; j < m->ny; j++)
            for (int kk = 0; kk <= m->nz; kk++) {
                int id = nidx(m, i, j, kk);
                m->x0[id] = xv[i];
                m->y0[id] = yv[j];
                m->z0[id] = zv[kk];
            }

    /* Check yv anti-symmetry: yv[(ny-j)%ny] == -yv[j] for j != 0 */
    for (int j = 1; j < m->ny; j++) {
        int jo = m->ny - j;
        if (fabs(yv[jo] + yv[j]) > 1e-13) {
            fprintf(stderr, "ERROR: y grid not anti-symmetric at j=%d: %.15g vs %.15g\n", j, yv[j], yv[jo]);
            exit(1);
        }
    }

    /* Build 5-tet alternating parity decomposition of each brick */
    m->ntets = (long)m->nx * m->ny * m->nz * 5L;
    m->tet_v   = (int *)malloc(m->ntets * 4L * sizeof(int));
    m->tet_c   = (double *)malloc(m->ntets * 12L * sizeof(double));
    m->tet_vol = (double *)malloc(m->ntets * sizeof(double));
    m->tet_b   = (double *)malloc(m->ntets * sizeof(double));
    m->tet_p0  = (double *)malloc(m->ntets * sizeof(double));

    /* Brick vertices: 0:(000), 1:(100), 2:(010), 3:(110), 4:(001), 5:(101), 6:(011), 7:(111) */
    static const int t5_even[5][4] = {
        {0, 1, 2, 4},
        {3, 2, 1, 7},
        {5, 4, 7, 1},
        {6, 7, 4, 2},
        {1, 2, 4, 7}
    };
    static const int t5_odd[5][4] = {
        {1, 3, 0, 5},
        {2, 0, 3, 6},
        {4, 5, 0, 6},
        {7, 6, 3, 5},
        {0, 3, 5, 6}
    };

    long e = 0;
    double tot_vol = 0.0;
    for (int i = 0; i < m->nx; i++) {
        double x0m = 0.5 * (xv[i] + xv[i + 1]);
        double p0m = P->p_base - 0.5 * x0m * x0m;
        for (int j = 0; j < m->ny; j++) {
            int j1 = j + 1;
            double ylo = yv[j];
            double yhi = (j + 1 < m->ny) ? yv[j + 1] : (yv[0] + 1.0);
            for (int kk = 0; kk < m->nz; kk++) {
                int v[8] = {
                    nidx(m, i,   j,  kk),
                    nidx(m, i+1, j,  kk),
                    nidx(m, i,   j1, kk),
                    nidx(m, i+1, j1, kk),
                    nidx(m, i,   j,  kk+1),
                    nidx(m, i+1, j,  kk+1),
                    nidx(m, i,   j1, kk+1),
                    nidx(m, i+1, j1, kk+1)
                };
                double pc[8][3] = {
                    {xv[i],   ylo, zv[kk]},
                    {xv[i+1], ylo, zv[kk]},
                    {xv[i],   yhi, zv[kk]},
                    {xv[i+1], yhi, zv[kk]},
                    {xv[i],   ylo, zv[kk+1]},
                    {xv[i+1], ylo, zv[kk+1]},
                    {xv[i],   yhi, zv[kk+1]},
                    {xv[i+1], yhi, zv[kk+1]}
                };
                const int (*tab)[4] = ((i + j + kk) & 1) ? t5_odd : t5_even;
                for (int t = 0; t < 5; t++) {
                    double tp[4][3];
                    for (int q = 0; q < 4; q++) {
                        int lv = tab[t][q];
                        m->tet_v[e * 4 + q] = v[lv];
                        tp[q][0] = pc[lv][0];
                        tp[q][1] = pc[lv][1];
                        tp[q][2] = pc[lv][2];
                    }
                    double vol = 0.0;
                    if (!build_tet(tp, &m->tet_c[e * 12], &vol)) {
                        /* swap two vertices to make positive orientation */
                        int tmp = tab[t][1];
                        (void)tmp;
                        double tp2[4][3];
                        int tv2[4] = {tab[t][0], tab[t][2], tab[t][1], tab[t][3]};
                        for (int q = 0; q < 4; q++) {
                            int lv = tv2[q];
                            m->tet_v[e * 4 + q] = v[lv];
                            tp2[q][0] = pc[lv][0];
                            tp2[q][1] = pc[lv][1];
                            tp2[q][2] = pc[lv][2];
                        }
                        if (!build_tet(tp2, &m->tet_c[e * 12], &vol)) {
                            fprintf(stderr, "ERROR: degenerate tet at (%d,%d,%d) t=%d\n", i, j, kk, t);
                            exit(1);
                        }
                    }
                    m->tet_vol[e] = vol;
                    m->tet_b[e] = x0m;
                    m->tet_p0[e] = p0m;
                    tot_vol += vol;
                    e++;
                }
            }
        }
    }
    double exp_vol = P->full_domain ? (2.0 * P->a * 1.0 * P->L) : (P->a * 1.0 * 0.5 * P->L);
    if (fabs(tot_vol - exp_vol) > 1e-12 * exp_vol) {
        fprintf(stderr, "ERROR: volume mismatch %.15g vs %.15g\n", tot_vol, exp_vol);
        exit(1);
    }

    /* Setup DOF mapping and symmetry constraints */
    m->dof_map = (int *)malloc(m->nnodes * 2 * sizeof(int));
    m->partner_node = (int *)malloc(m->nnodes * sizeof(int));
    m->partner_sx = (int *)malloc(m->nnodes * sizeof(int));
    m->partner_sy = (int *)malloc(m->nnodes * sizeof(int));
    m->node_wall = (int *)calloc(m->nnodes, sizeof(int));
    m->sym_src = (int *)malloc(m->nnodes * 2 * sizeof(int));
    m->sym_dst = (int *)malloc(m->nnodes * 2 * sizeof(int));
    m->sym_sgn = (int *)malloc(m->nnodes * 2 * sizeof(int));
    m->n_sym = 0;

    for (int id = 0; id < m->nnodes; id++) {
        m->dof_map[id*2] = -99;
        m->dof_map[id*2+1] = -99;
        m->partner_node[id] = -1;
    }

    int nd = 0;
    for (int i = 0; i <= m->nx; i++) {
        for (int j = 0; j < m->ny; j++) {
            for (int kk = 0; kk <= m->nz; kk++) {
                int id = nidx(m, i, j, kk);
                int at_z0 = (kk == 0);
                int at_zL = (P->full_domain && kk == m->nz);
                int at_zmid = (!P->full_domain && kk == m->nz);
                int at_x0 = (!P->full_domain && i == 0);
                int at_wall_p = (i == m->nx);
                int at_wall_m = (P->full_domain && i == 0);
                if (at_wall_p) m->node_wall[id] = +1;
                else if (at_wall_m) m->node_wall[id] = -1;

                if (at_z0 || at_zL) {
                    m->dof_map[id*2]   = -1;
                    m->dof_map[id*2+1] = -1;
                    continue;
                }

                int jo = (m->ny - j) % m->ny; /* maps y0 -> -y0 */
                if (at_x0 && at_zmid) {
                    /* S1+S2: xi_x = 0 always; xi_y odd in y0 */
                    m->dof_map[id*2] = -1;
                    if (j == 0 || j == m->ny / 2) {
                        m->dof_map[id*2+1] = -1;
                    } else if (j < m->ny / 2) {
                        m->dof_map[id*2+1] = nd++;
                    } else {
                        int pid = nidx(m, i, jo, kk);
                        m->dof_map[id*2+1] = -3;
                        m->sym_src[m->n_sym] = pid*2+1;
                        m->sym_dst[m->n_sym] = id*2+1;
                        m->sym_sgn[m->n_sym] = -1;
                        m->n_sym++;
                    }
                    continue;
                }
                if (at_x0) {
                    /* S1: xi_x(-y0) = -xi_x(y0), xi_y(-y0) = -xi_y(y0) */
                    if (j == 0 || j == m->ny / 2) {
                        m->dof_map[id*2]   = -1;
                        m->dof_map[id*2+1] = -1;
                    } else if (j < m->ny / 2) {
                        m->dof_map[id*2]   = nd++;
                        m->dof_map[id*2+1] = nd++;
                    } else {
                        int pid = nidx(m, i, jo, kk);
                        m->dof_map[id*2]   = -3;
                        m->dof_map[id*2+1] = -3;
                        m->sym_src[m->n_sym] = pid*2;
                        m->sym_dst[m->n_sym] = id*2;
                        m->sym_sgn[m->n_sym] = -1;
                        m->n_sym++;
                        m->sym_src[m->n_sym] = pid*2+1;
                        m->sym_dst[m->n_sym] = id*2+1;
                        m->sym_sgn[m->n_sym] = -1;
                        m->n_sym++;
                    }
                    continue;
                }
                if (at_zmid) {
                    /* S2: xi_x even in y0, xi_y odd in y0 (and wall sets xi_x if i==nx) */
                    if (j == 0 || j == m->ny / 2) {
                        m->dof_map[id*2]   = at_wall_p ? -2 : nd++;
                        m->dof_map[id*2+1] = -1;
                    } else if (j < m->ny / 2) {
                        m->dof_map[id*2]   = at_wall_p ? -2 : nd++;
                        m->dof_map[id*2+1] = nd++;
                    } else {
                        int pid = nidx(m, i, jo, kk);
                        if (at_wall_p) {
                            m->dof_map[id*2] = -2;
                        } else {
                            m->dof_map[id*2] = -3;
                            m->sym_src[m->n_sym] = pid*2;
                            m->sym_dst[m->n_sym] = id*2;
                            m->sym_sgn[m->n_sym] = +1;
                            m->n_sym++;
                        }
                        m->dof_map[id*2+1] = -3;
                        m->sym_src[m->n_sym] = pid*2+1;
                        m->sym_dst[m->n_sym] = id*2+1;
                        m->sym_sgn[m->n_sym] = -1;
                        m->n_sym++;
                    }
                    continue;
                }
                /* General interior or wall node */
                m->dof_map[id*2]   = (at_wall_p || at_wall_m) ? -2 : nd++;
                m->dof_map[id*2+1] = nd++;
            }
        }
    }
    m->n_dofs = nd;
    m->dof_node = (int *)malloc(nd * sizeof(int));
    m->dof_comp = (int *)malloc(nd * sizeof(int));
    for (int id = 0; id < m->nnodes; id++) {
        for (int c = 0; c < 2; c++) {
            int d = m->dof_map[id*2 + c];
            if (d >= 0) {
                m->dof_node[d] = id;
                m->dof_comp[d] = c;
            }
        }
    }
    free(xv); free(yv); free(zv);
    return m;
}

static void free_mesh(Mesh *m) {
    free(m->x0); free(m->y0); free(m->z0); free(m->x_wall_sin);
    free(m->tet_v); free(m->tet_c); free(m->tet_vol); free(m->tet_b); free(m->tet_p0);
    free(m->dof_map); free(m->partner_node); free(m->partner_sx); free(m->partner_sy);
    free(m->node_wall); free(m->dof_node); free(m->dof_comp);
    free(m->sym_src); free(m->sym_dst); free(m->sym_sgn);
    free(m);
}

/* Expand independent DOF vector u -> full nodal displacements xi[nnodes*2] */
static void unpack_u(const Mesh *m, const double *u, double *xi) {
    for (int id = 0; id < m->nnodes; id++) {
        int dx = m->dof_map[id*2];
        int dy = m->dof_map[id*2+1];
        if (dx >= 0) xi[id*2] = u[dx];
        else if (dx == -1) xi[id*2] = 0.0;
        if (dy >= 0) xi[id*2+1] = u[dy];
        else if (dy == -1) xi[id*2+1] = 0.0;
    }
    for (int s = 0; s < m->n_sym; s++) {
        xi[m->sym_dst[s]] = m->sym_sgn[s] * xi[m->sym_src[s]];
    }
    /* Wall nodes: xi_x = -sgn * delta * cos(k * (y0 + xi_y)) * sin(pi*z0/L) */
    for (int id = 0; id < m->nnodes; id++) {
        int w = m->node_wall[id];
        if (w != 0 && m->dof_map[id*2] == -2) {
            int kk = id % m->nzp;
            double y = m->y0[id] + xi[id*2+1];
            xi[id*2] = -(double)w * m->delta * cos(m->k * y) * m->x_wall_sin[kk];
        }
    }
}

/* Restrict full nodal gradient g_xi[nnodes*2] -> independent DOF gradient g_u[n_dofs] */
static void pack_grad(const Mesh *m, const double *xi, const double *g_xi_in, double *g_xi_work, double *g_u) {
    memcpy(g_xi_work, g_xi_in, (size_t)m->nnodes * 2 * sizeof(double));
    /* Wall chain rule: d xi_x / d xi_y = +sgn * delta * k * sin(k * y) * sin(pi*z0/L) */
    for (int id = 0; id < m->nnodes; id++) {
        int w = m->node_wall[id];
        if (w != 0 && m->dof_map[id*2] == -2) {
            int kk = id % m->nzp;
            double y = m->y0[id] + xi[id*2+1];
            double dg_dy = (double)w * m->delta * m->k * sin(m->k * y) * m->x_wall_sin[kk];
            g_xi_work[id*2+1] += dg_dy * g_xi_work[id*2];
            g_xi_work[id*2] = 0.0;
        }
    }
    /* Symmetry adjoint */
    for (int s = m->n_sym - 1; s >= 0; s--) {
        g_xi_work[m->sym_src[s]] += m->sym_sgn[s] * g_xi_work[m->sym_dst[s]];
        g_xi_work[m->sym_dst[s]] = 0.0;
    }
    for (int d = 0; d < m->n_dofs; d++) {
        g_u[d] = g_xi_work[m->dof_node[d]*2 + m->dof_comp[d]];
    }
}

/* Evaluate energy V, nodal gradient g_xi (if non-NULL), diagonal Hessian h_xi (if non-NULL),
 * min(J), max(|J-1|). Returns 0 if any tet has J <= 0.
 * Uses OpenMP reduction with per-thread gradient buffers (fast & deterministic!).
 */
static int eval_energy(const Mesh *m, const double *xi,
                       double *V_out, double *g_xi, double *h_xi,
                       double *minJ_out, double *maxJdev_out,
                       int n_threads, double **thr_g, double **thr_h) {
    const long nt = m->ntets;
    const int nn2 = m->nnodes * 2;
    const double gm1 = m->gamma - 1.0;
    const double inv_gm1 = 1.0 / gm1;
    const double gam = m->gamma;
    const double lam = m->lambda_inc;

    double V_tot = 0.0;
    double minJ = 1e300;
    double maxJdev = 0.0;
    int bad = 0;

    if (g_xi) {
        for (int t = 0; t < n_threads; t++)
            memset(thr_g[t], 0, (size_t)nn2 * sizeof(double));
    }
    if (h_xi) {
        for (int t = 0; t < n_threads; t++)
            memset(thr_h[t], 0, (size_t)nn2 * sizeof(double));
    }

    #pragma omp parallel num_threads(n_threads) reduction(+:V_tot) reduction(min:minJ) reduction(max:maxJdev) reduction(|:bad)
    {
        int tid = omp_get_thread_num();
        double *gl = g_xi ? thr_g[tid] : NULL;
        double *hl = h_xi ? thr_h[tid] : NULL;

        #pragma omp for schedule(static)
        for (long e = 0; e < nt; e++) {
            const int *tv = &m->tet_v[e * 4];
            const double *c = &m->tet_c[e * 12];
            double vol = m->tet_vol[e];
            double b = m->tet_b[e];
            double p0 = m->tet_p0[e];

            double dxx = 0.0, dxy = 0.0, dxz = 0.0;
            double dyx = 0.0, dyy = 0.0, dyz = 0.0;
            for (int q = 0; q < 4; q++) {
                int id = tv[q];
                double ux = xi[id*2];
                double uy = xi[id*2+1];
                double cx = c[q*3], cy = c[q*3+1], cz = c[q*3+2];
                dxx += cx * ux; dxy += cy * ux; dxz += cz * ux;
                dyx += cx * uy; dyy += cy * uy; dyz += cz * uy;
            }
            double xx = 1.0 + dxx, xy = dxy, xz = dxz;
            double yx = dyx, yy = 1.0 + dyy, yz = dyz;
            double J = xx * yy - xy * yx;
            if (J <= 0.0) {
                bad = 1;
                if (J < minJ) minJ = J;
                continue;
            }
            if (J < minJ) minJ = J;
            double jdev = fabs(J - 1.0);
            if (jdev > maxJdev) maxJdev = jdev;

            double invJ = 1.0 / J;
            double bx = b * xy + xz;
            double by = b * yy + yz;
            double S = bx * bx + by * by + 1.0;
            double Jpow = pow(J, -gm1);
            double W = p0 * inv_gm1 * Jpow + 0.5 * S * invJ;
            if (lam > 0.0) W += 0.5 * lam * (J - 1.0) * (J - 1.0);
            V_tot += vol * W;

            if (gl) {
                double pJ = p0 * Jpow * invJ; /* p0 * J^(-gamma) */
                double Peff = pJ + 0.5 * S * invJ * invJ;
                if (lam > 0.0) Peff -= lam * (J - 1.0);

                double Wxx = -Peff * yy;
                double Wxy =  Peff * yx + (b * invJ) * bx;
                double Wxz =  invJ * bx;
                double Wyx =  Peff * xy;
                double Wyy = -Peff * xx + (b * invJ) * by;
                double Wyz =  invJ * by;

                /* Approximate positive-definite diagonal curvature for preconditioning */
                double K_J = gam * pJ * invJ + S * invJ * invJ * invJ + lam;
                double K_b = invJ;

                for (int q = 0; q < 4; q++) {
                    int id = tv[q];
                    double cx = c[q*3], cy = c[q*3+1], cz = c[q*3+2];
                    gl[id*2]   += vol * (Wxx * cx + Wxy * cy + Wxz * cz);
                    gl[id*2+1] += vol * (Wyx * cx + Wyy * cy + Wyz * cz);
                    if (hl) {
                        double dJdx = cx * yy - cy * yx;
                        double dJdy = cy * xx - cx * xy;
                        double dbdx = b * cy + cz;
                        double dbdy = b * cy + cz;
                        hl[id*2]   += vol * (K_J * dJdx * dJdx + K_b * dbdx * dbdx);
                        hl[id*2+1] += vol * (K_J * dJdy * dJdy + K_b * dbdy * dbdy);
                    }
                }
            }
        }
    }

    if (g_xi) {
        memset(g_xi, 0, (size_t)nn2 * sizeof(double));
        for (int t = 0; t < n_threads; t++) {
            const double *gt = thr_g[t];
            for (int i = 0; i < nn2; i++) g_xi[i] += gt[i];
        }
    }
    if (h_xi) {
        memset(h_xi, 0, (size_t)nn2 * sizeof(double));
        for (int t = 0; t < n_threads; t++) {
            const double *ht = thr_h[t];
            for (int i = 0; i < nn2; i++) h_xi[i] += ht[i];
        }
    }

    *V_out = V_tot;
    *minJ_out = minJ;
    *maxJdev_out = maxJdev;
    return bad ? 0 : 1;
}

/* Measure j_z(0, 0, z) along the z-axis (line x0=0, y0=0) and global max j_z.
 * Method: at each z-level kk, we compute B = (bx/J, by/J, 1/J) in every tet touching (0,0,z_kk)
 * or better: use exact Stokes circulation integral around small loops in the z=const plane
 * around (0,0), AND compute j_z on bricks bordering x0=0, y0=0!
 * Even more accurate: fit B_x, B_y locally around (x, y) = (0, 0) using all tets in the first ring
 * around (x0=0, y0=0) at each z-slab, via weighted linear least squares:
 *   B_x = a0 + a1*x + a2*y,  B_y = b0 + b1*x + b2*y  =>  j_z = b1 - a2.
 * Note: since S1 gives B_perp(0,0,z) = 0, a0 = b0 = 0 identically!
 * We also compute the discrete Stokes circulation on the 1st-ring loop around (0,0).
 */
typedef struct {
    double j_mean;
    double j_std;
    double j_z0;
    double j_zmid;
    double j_zmin;
    double j_zmax;
    double j_mean_A;   /* exact axis derivative formula */
    double j_std_A;
    double j_z0_A;
    double j_zmid_A;
    double j_mean_stokes; /* Stokes circulation around first cell loop */
    double j_std_stokes;
    double minJ_axis;
    double maxJ_axis;
    double dxi_x_dx0_mid;
    double dy_dy0_mid;
    double max_jz_global;
    double max_jz_z0;
    double max_jz_zmid;
    double dx0_min, dy0_min, dz0_min;
    double wall_slip_max;
} Diag;

/* Evaluate exact continuum-limit axis formula j_z(0,0,z_kk) from nodal xi via 2nd-order one-sided/centered FD.
 * At (0,0,z): x=y=0, x_z=y_z=0, so
 *   j_z = [ y_y*(y_y + y_zx) - y_x*y_zy + x_y*(x_y + x_zx) - x_x*x_zy ] / J^2.
 */
static void compute_axis_exact_fd(const Mesh *m, const double *xi, double *jzA, double *JA,
                                  double *j_mean_A, double *j_std_A, double *j_z0_A, double *j_zmid_A) {
    int i0 = m->full_domain ? (m->nx / 2) : 0;
    int j0 = m->ny / 2;
    int kz_max = m->full_domain ? m->nz : m->nz; /* nodes 0..nz */
    int nzp = m->nzp;
    double dx1 = m->x0[nidx(m, i0+1, j0, 0)] - m->x0[nidx(m, i0, j0, 0)];
    double dx2 = m->x0[nidx(m, i0+2, j0, 0)] - m->x0[nidx(m, i0, j0, 0)];
    double dy1 = m->y0[nidx(m, i0, j0+1, 0)] - m->y0[nidx(m, i0, j0, 0)];
    double dy2 = m->y0[nidx(m, i0, j0+2, 0)] - m->y0[nidx(m, i0, j0, 0)];

    /* Non-uniform 2nd-order one-sided derivative at i0 (using i0, i0+1, i0+2) */
    double c0x = -(dx1 + dx2) / (dx1 * dx2);
    double c1x =  dx2 / (dx1 * (dx2 - dx1));
    double c2x = -dx1 / (dx2 * (dx2 - dx1));
    /* Centered 2nd-order derivative in y (symmetric grid: dy(j0+1) = -dy(j0-1) = dy1) */
    (void)dy2;

    double *x_x = (double *)malloc(nzp * sizeof(double));
    double *x_y = (double *)malloc(nzp * sizeof(double));
    double *y_x = (double *)malloc(nzp * sizeof(double));
    double *y_y = (double *)malloc(nzp * sizeof(double));

    for (int kk = 0; kk <= kz_max; kk++) {
        if (m->full_domain) {
            /* symmetric x grid around i0 */
            int im = nidx(m, i0-1, j0, kk), ip = nidx(m, i0+1, j0, kk);
            x_x[kk] = 1.0 + (xi[ip*2]   - xi[im*2])   / (2.0 * dx1);
            y_x[kk] =       (xi[ip*2+1] - xi[im*2+1]) / (2.0 * dx1);
        } else {
            int i_0 = nidx(m, i0, j0, kk), i_1 = nidx(m, i0+1, j0, kk), i_2 = nidx(m, i0+2, j0, kk);
            x_x[kk] = 1.0 + c0x*xi[i_0*2]   + c1x*xi[i_1*2]   + c2x*xi[i_2*2];
            y_x[kk] =       c0x*xi[i_0*2+1] + c1x*xi[i_1*2+1] + c2x*xi[i_2*2+1];
        }
        int jm = nidx(m, i0, j0-1, kk), jp = nidx(m, i0, j0+1, kk);
        x_y[kk] =       (xi[jp*2]   - xi[jm*2])   / (2.0 * dy1);
        y_y[kk] = 1.0 + (xi[jp*2+1] - xi[jm*2+1]) / (2.0 * dy1);
    }

    double sum = 0.0, sum2 = 0.0;
    for (int kk = 0; kk <= kz_max; kk++) {
        double xx_z, xy_z, yx_z, yy_z;
        if (kk == 0) {
            double h1 = m->z0[1] - m->z0[0], h2 = m->z0[2] - m->z0[0];
            double w0 = -(h1+h2)/(h1*h2), w1 = h2/(h1*(h2-h1)), w2 = -h1/(h2*(h2-h1));
            xx_z = w0*x_x[0]+w1*x_x[1]+w2*x_x[2];
            xy_z = w0*x_y[0]+w1*x_y[1]+w2*x_y[2];
            yx_z = w0*y_x[0]+w1*y_x[1]+w2*y_x[2];
            yy_z = w0*y_y[0]+w1*y_y[1]+w2*y_y[2];
        } else if (kk == kz_max) {
            if (!m->full_domain) {
                /* S2 at z=L/2: x_x, y_y are even in (z-L/2), x_y, y_x are odd in (z-L/2) */
                double h1 = m->z0[kk] - m->z0[kk-1], h2 = m->z0[kk] - m->z0[kk-2];
                /* Use symmetric mirror points: f(kk+1)=+-f(kk-1) */
                xx_z = 0.0;
                yy_z = 0.0;
                double w0 = (h1+h2)/(h1*h2), w1 = -h2/(h1*(h2-h1)), w2 = h1/(h2*(h2-h1));
                xy_z = w0*x_y[kk] + w1*x_y[kk-1] + w2*x_y[kk-2];
                yx_z = w0*y_x[kk] + w1*y_x[kk-1] + w2*y_x[kk-2];
                (void)xx_z; (void)yy_z;
            } else {
                double h1 = m->z0[kk] - m->z0[kk-1], h2 = m->z0[kk] - m->z0[kk-2];
                double w0 = (h1+h2)/(h1*h2), w1 = -h2/(h1*(h2-h1)), w2 = h1/(h2*(h2-h1));
                xx_z = w0*x_x[kk]+w1*x_x[kk-1]+w2*x_x[kk-2];
                xy_z = w0*x_y[kk]+w1*x_y[kk-1]+w2*x_y[kk-2];
                yx_z = w0*y_x[kk]+w1*y_x[kk-1]+w2*y_x[kk-2];
                yy_z = w0*y_y[kk]+w1*y_y[kk-1]+w2*y_y[kk-2];
            }
        } else {
            double hm = m->z0[kk] - m->z0[kk-1], hp = m->z0[kk+1] - m->z0[kk];
            double wm = -hp / (hm * (hm + hp));
            double wc = (hp - hm) / (hm * hp);
            double wp =  hm / (hp * (hm + hp));
            xx_z = wm*x_x[kk-1]+wc*x_x[kk]+wp*x_x[kk+1];
            xy_z = wm*x_y[kk-1]+wc*x_y[kk]+wp*x_y[kk+1];
            yx_z = wm*y_x[kk-1]+wc*y_x[kk]+wp*y_x[kk+1];
            yy_z = wm*y_y[kk-1]+wc*y_y[kk]+wp*y_y[kk+1];
        }
        (void)xx_z; (void)yy_z;
        double J = x_x[kk]*y_y[kk] - x_y[kk]*y_x[kk];
        double jz = (y_y[kk]*(y_y[kk] + yx_z) - y_x[kk]*yy_z + x_y[kk]*(x_y[kk] + xx_z) - x_x[kk]*xy_z) / (J * J);
        jzA[kk] = jz;
        JA[kk] = J;
        sum += jz;
        sum2 += jz * jz;
    }
    double mean = sum / (kz_max + 1);
    double var = sum2 / (kz_max + 1) - mean * mean;
    *j_mean_A = mean;
    *j_std_A = (var > 0.0) ? sqrt(var) : 0.0;
    *j_z0_A = jzA[0];
    *j_zmid_A = m->full_domain ? jzA[kz_max/2] : jzA[kz_max];

    free(x_x); free(x_y); free(y_x); free(y_y);
}

static void compute_diagnostics(const Mesh *m, const double *xi, Diag *D, const char *axis_csv, const char *slice_csv) {
    int nz = m->nz;
    double *jz_slab = (double *)calloc(nz, sizeof(double));
    double *J_slab  = (double *)calloc(nz, sizeof(double));
    double *z_slab  = (double *)calloc(nz, sizeof(double));
    double *jzA = (double *)calloc(m->nzp, sizeof(double));
    double *JA  = (double *)calloc(m->nzp, sizeof(double));

    compute_axis_exact_fd(m, xi, jzA, JA, &D->j_mean_A, &D->j_std_A, &D->j_z0_A, &D->j_zmid_A);

    int j0 = m->ny / 2; /* y0 = 0 */
    int i0 = m->full_domain ? (m->nx / 2) : 0; /* x0 = 0 */

    FILE *faxis = axis_csv ? fopen(axis_csv, "w") : NULL;
    if (faxis) fprintf(faxis, "z,jz_axis_LLS,J_axis,jz_axis_exactFD,J_exactFD,jz_times_J_FD\n");

    double max_jz_glob = 0.0, max_jz_z0 = 0.0, max_jz_zmid = 0.0;
    FILE *fsl = slice_csv ? fopen(slice_csv, "w") : NULL;
    if (fsl) fprintf(fsl, "plane,xc,yc,zc,Bx,By,Bz,J,jz_est\n");

    double *nodal_Bx = (double *)calloc(m->nnodes, sizeof(double));
    double *nodal_By = (double *)calloc(m->nnodes, sizeof(double));
    double *nodal_Bz = (double *)calloc(m->nnodes, sizeof(double));
    double *nodal_V  = (double *)calloc(m->nnodes, sizeof(double));

    long e = 0;
    double *s_Axx = (double *)calloc(nz, sizeof(double));
    double *s_Axy = (double *)calloc(nz, sizeof(double));
    double *s_Ayy = (double *)calloc(nz, sizeof(double));
    double *s_bx_x = (double *)calloc(nz, sizeof(double));
    double *s_bx_y = (double *)calloc(nz, sizeof(double));
    double *s_by_x = (double *)calloc(nz, sizeof(double));
    double *s_by_y = (double *)calloc(nz, sizeof(double));
    double *s_Jsum = (double *)calloc(nz, sizeof(double));
    double *s_Wsum = (double *)calloc(nz, sizeof(double));

    for (int i = 0; i < m->nx; i++) {
        int near_x = m->full_domain ? (i >= i0 - 2 && i < i0 + 2) : (i < 2);
        for (int j = 0; j < m->ny; j++) {
            int near_y = (j >= j0 - 2 && j < j0 + 2);
            for (int kk = 0; kk < m->nz; kk++) {
                double xc_z = 0.0;
                for (int t = 0; t < 5; t++, e++) {
                    const int *tv = &m->tet_v[e * 4];
                    const double *c = &m->tet_c[e * 12];
                    double vol = m->tet_vol[e];
                    double b = m->tet_b[e];
                    double dxx=0, dxy=0, dxz=0, dyx=0, dyy=0, dyz=0;
                    double xc=0, yc=0, zc=0, x0c=0;
                    for (int q = 0; q < 4; q++) {
                        int id = tv[q];
                        double ux = xi[id*2], uy = xi[id*2+1];
                        double cx = c[q*3], cy = c[q*3+1], cz = c[q*3+2];
                        dxx += cx*ux; dxy += cy*ux; dxz += cz*ux;
                        dyx += cx*uy; dyy += cy*uy; dyz += cz*uy;
                        x0c += m->x0[id];
                        xc += m->x0[id] + ux;
                        yc += m->y0[id] + uy;
                        zc += m->z0[id];
                    }
                    xc *= 0.25; yc *= 0.25; zc *= 0.25; x0c *= 0.25;
                    xc_z = zc;
                    double xx = 1.0+dxx, xy = dxy, xz = dxz;
                    double yx = dyx, yy = 1.0+dyy, yz = dyz;
                    double J = xx*yy - xy*yx;
                    double invJ = 1.0 / J;
                    double Bx = (b*xy + xz) * invJ;
                    double By = (b*yy + yz) * invJ;
                    double Bz = invJ;

                    for (int q = 0; q < 4; q++) {
                        int id = tv[q];
                        nodal_Bx[id] += vol * Bx;
                        nodal_By[id] += vol * By;
                        nodal_Bz[id] += vol * Bz;
                        nodal_V[id]  += vol;
                    }

                    if (near_x && near_y) {
                        /* Use exact centroid b_c = x0c for LLS fit so delta=0 gives j_z=1.000000 exactly! */
                        double Bx_c = (x0c*xy + xz) * invJ;
                        double By_c = (x0c*yy + yz) * invJ;
                        double w = vol;
                        s_Axx[kk] += w * xc * xc;
                        s_Axy[kk] += w * xc * yc;
                        s_Ayy[kk] += w * yc * yc;
                        s_bx_x[kk] += w * Bx_c * xc;
                        s_bx_y[kk] += w * Bx_c * yc;
                        s_by_x[kk] += w * By_c * xc;
                        s_by_y[kk] += w * By_c * yc;
                        s_Jsum[kk] += w * J;
                        s_Wsum[kk] += w;
                    }
                }
                z_slab[kk] = xc_z;
            }
        }
    }

    for (int id = 0; id < m->nnodes; id++) {
        if (nodal_V[id] > 0.0) {
            nodal_Bx[id] /= nodal_V[id];
            nodal_By[id] /= nodal_V[id];
            nodal_Bz[id] /= nodal_V[id];
        }
    }

    /* Discrete Stokes circulation around 2nd-ring loop in (x0,y0) at each z-node (actually use B_c from nodal gradient) */
    D->j_mean_stokes = 0.0;
    D->j_std_stokes = 0.0;

    e = 0;
    for (int i = 0; i < m->nx; i++) {
        for (int j = 0; j < m->ny; j++) {
            for (int kk = 0; kk < m->nz; kk++) {
                for (int t = 0; t < 5; t++, e++) {
                    const int *tv = &m->tet_v[e * 4];
                    const double *c = &m->tet_c[e * 12];
                    double dxx=0, dxy=0, dyx=0, dyy=0;
                    double dBxdx0=0, dBxdy0=0, dBydx0=0, dBydy0=0;
                    double xc=0, yc=0, zc=0, Bx=0, By=0, Bz=0;
                    for (int q = 0; q < 4; q++) {
                        int id = tv[q];
                        double ux=xi[id*2], uy=xi[id*2+1];
                        double cx=c[q*3], cy=c[q*3+1];
                        dxx += cx*ux; dxy += cy*ux;
                        dyx += cx*uy; dyy += cy*uy;
                        dBxdx0 += cx*nodal_Bx[id]; dBxdy0 += cy*nodal_Bx[id];
                        dBydx0 += cx*nodal_By[id]; dBydy0 += cy*nodal_By[id];
                        xc += m->x0[id]+ux; yc += m->y0[id]+uy; zc += m->z0[id];
                        Bx += nodal_Bx[id]; By += nodal_By[id]; Bz += nodal_Bz[id];
                    }
                    xc*=0.25; yc*=0.25; zc*=0.25; Bx*=0.25; By*=0.25; Bz*=0.25;
                    double xx=1+dxx, xy=dxy, yx=dyx, yy=1+dyy;
                    double J = xx*yy - xy*yx;
                    double invJ = 1.0/J;
                    double dBydx = (yy*dBydx0 - yx*dBydy0)*invJ;
                    double dBxdy = (-xy*dBxdx0 + xx*dBxdy0)*invJ;
                    double jz = dBydx - dBxdy;
                    if (fabs(jz) > max_jz_glob) max_jz_glob = fabs(jz);
                    if (kk == 0 && fabs(jz) > max_jz_z0) max_jz_z0 = fabs(jz);
                    if (kk == nz-1 && fabs(jz) > max_jz_zmid) max_jz_zmid = fabs(jz);
                    if (fsl && (kk == 0 || kk == nz-1 || (m->full_domain && kk == nz/2)) && t == 4 && fabs(xc) < 0.12 && fabs(yc) < 0.5) {
                        const char *pl = (kk == 0) ? "z0" : "zmid";
                        fprintf(fsl, "%s,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n",
                                pl, xc, yc, zc, Bx, By, Bz, J, jz);
                    }
                }
            }
        }
    }
    if (fsl) fclose(fsl);

    double sum = 0.0, sum2 = 0.0, jmin = 1e300, jmax = -1e300;
    double Jmin = 1e300, Jmax = -1e300;
    for (int kk = 0; kk < nz; kk++) {
        double det = s_Axx[kk]*s_Ayy[kk] - s_Axy[kk]*s_Axy[kk];
        double a2 = (-s_Axy[kk]*s_bx_x[kk] + s_Axx[kk]*s_bx_y[kk]) / det;
        double b1 = ( s_Ayy[kk]*s_by_x[kk] - s_Axy[kk]*s_by_y[kk]) / det;
        jz_slab[kk] = b1 - a2;
        J_slab[kk] = s_Jsum[kk] / s_Wsum[kk];
        sum += jz_slab[kk];
        sum2 += jz_slab[kk]*jz_slab[kk];
        if (jz_slab[kk] < jmin) jmin = jz_slab[kk];
        if (jz_slab[kk] > jmax) jmax = jz_slab[kk];
        if (J_slab[kk] < Jmin) Jmin = J_slab[kk];
        if (J_slab[kk] > Jmax) Jmax = J_slab[kk];
        if (faxis) fprintf(faxis, "%.8g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                           z_slab[kk], jz_slab[kk], J_slab[kk], jzA[kk], JA[kk], jzA[kk]*JA[kk]);
    }
    if (faxis) fclose(faxis);

    double mean = sum / nz;
    double var = sum2 / nz - mean * mean;
    D->j_mean = mean;
    D->j_std = (var > 0.0) ? sqrt(var) : 0.0;
    D->j_z0 = jz_slab[0];
    D->j_zmid = m->full_domain ? jz_slab[nz/2] : jz_slab[nz-1];
    D->j_zmin = jmin;
    D->j_zmax = jmax;
    D->minJ_axis = Jmin;
    D->maxJ_axis = Jmax;
    D->max_jz_global = max_jz_glob;
    D->max_jz_z0 = max_jz_z0;
    D->max_jz_zmid = max_jz_zmid;

    int kmid = m->full_domain ? (nz/2) : nz;
    int id0 = nidx(m, i0, j0, kmid);
    int id1x = nidx(m, i0+1, j0, kmid);
    int id1y = nidx(m, i0, j0+1, kmid);
    D->dxi_x_dx0_mid = (xi[id1x*2] - xi[id0*2]) / (m->x0[id1x] - m->x0[id0]);
    D->dy_dy0_mid = 1.0 + (xi[id1y*2+1] - xi[id0*2+1]) / (m->y0[id1y] - m->y0[id0]);
    D->dx0_min = m->x0[nidx(m, i0+1, j0, 0)] - m->x0[nidx(m, i0, j0, 0)];
    D->dy0_min = m->y0[nidx(m, i0, j0+1, 0)] - m->y0[nidx(m, i0, j0, 0)];
    D->dz0_min = m->z0[1] - m->z0[0];

    free(jz_slab); free(J_slab); free(z_slab); free(jzA); free(JA);
    free(nodal_Bx); free(nodal_By); free(nodal_Bz); free(nodal_V);
    free(s_Axx); free(s_Axy); free(s_Ayy);
    free(s_bx_x); free(s_bx_y); free(s_by_x); free(s_by_y);
    free(s_Jsum); free(s_Wsum);
}

/* Smooth initial guess consistent with wall and footpoint BCs */
static void init_guess(const Mesh *m, double *xi) {
    for (int id = 0; id < m->nnodes; id++) {
        double x0 = m->x0[id], y0 = m->y0[id], z0 = m->z0[id];
        double s = sin(M_PI * z0 / m->L);
        /* Linearly ramp xi_x from 0 at x0=0 to wall value at x0=+-a */
        double fac = sinh(m->k * x0) / sinh(m->k * m->a);
        xi[id*2]   = -m->delta * fac * cos(m->k * y0) * s;
        xi[id*2+1] = 0.0;
    }
}

/* Save / load solution on grid (x0, y0, z0, xi_x, xi_y) for continuation / prolongation */
static void save_sol(const char *path, const Mesh *m, const double *xi) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); return; }
    int hdr[4] = {m->nx, m->ny, m->nz, m->full_domain};
    double dhr[4] = {m->a, m->k, m->delta, m->L};
    fwrite(hdr, sizeof(int), 4, f);
    fwrite(dhr, sizeof(double), 4, f);
    fwrite(m->x0, sizeof(double), m->nnodes, f);
    fwrite(m->y0, sizeof(double), m->nnodes, f);
    fwrite(m->z0, sizeof(double), m->nnodes, f);
    fwrite(xi, sizeof(double), (size_t)m->nnodes * 2, f);
    fclose(f);
}

/* Trilinear interpolation from saved mesh (possibly different L, scaled linearly in z/L, and different grid packing!) */
static int load_and_interp(const char *path, const Mesh *m, double *xi_out) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    int hdr[4]; double dhr[4];
    if (fread(hdr, sizeof(int), 4, f) != 4 || fread(dhr, sizeof(double), 4, f) != 4) {
        fclose(f); return 0;
    }
    int ox = hdr[0], oy = hdr[1], oz = hdr[2], ofull = hdr[3];
    double oL = dhr[3];
    int on = (ox+1)*oy*(oz+1);
    double *ox0 = (double *)malloc(on*sizeof(double));
    double *oy0 = (double *)malloc(on*sizeof(double));
    double *oz0 = (double *)malloc(on*sizeof(double));
    double *oxi = (double *)malloc((size_t)on*2*sizeof(double));
    if (fread(ox0, sizeof(double), on, f) != (size_t)on ||
        fread(oy0, sizeof(double), on, f) != (size_t)on ||
        fread(oz0, sizeof(double), on, f) != (size_t)on ||
        fread(oxi, sizeof(double), (size_t)on*2, f) != (size_t)on*2) {
        fclose(f); free(ox0); free(oy0); free(oz0); free(oxi); return 0;
    }
    fclose(f);

    if (ofull != m->full_domain) {
        fprintf(stderr, "ERROR: init file full_domain mismatch\n");
        free(ox0); free(oy0); free(oz0); free(oxi); return 0;
    }
    /* Extract 1D axes */
    double *ax = (double *)malloc((ox+1)*sizeof(double));
    double *ay = (double *)malloc((oy+1)*sizeof(double));
    double *az = (double *)malloc((oz+1)*sizeof(double));
    for (int i = 0; i <= ox; i++) ax[i] = ox0[i*oy*(oz+1)];
    for (int j = 0; j < oy; j++)  ay[j] = oy0[j*(oz+1)];
    ay[oy] = ay[0] + 1.0;
    for (int kk = 0; kk <= oz; kk++) az[kk] = oz0[kk] / oL; /* normalized z/L */

    for (int id = 0; id < m->nnodes; id++) {
        double x = m->x0[id], y = m->y0[id], z = m->z0[id] / m->L;
        /* binary/linear search */
        int ix = 0; while (ix < ox-1 && ax[ix+1] < x) ix++;
        int iy = 0; while (iy < oy-1 && ay[iy+1] < y) iy++;
        int iz = 0; while (iz < oz-1 && az[iz+1] < z) iz++;
        double tx = (x - ax[ix]) / (ax[ix+1] - ax[ix]);
        double ty = (y - ay[iy]) / (ay[iy+1] - ay[iy]);
        double tz = (z - az[iz]) / (az[iz+1] - az[iz]);
        if (tx < 0) tx = 0; if (tx > 1) tx = 1;
        if (ty < 0) ty = 0; if (ty > 1) ty = 1;
        if (tz < 0) tz = 0; if (tz > 1) tz = 1;
        int j0 = iy, j1 = (iy+1)%oy;
        for (int c = 0; c < 2; c++) {
            double v000 = oxi[((ix  )*oy + j0)*(oz+1)*2 + iz*2 + c];
            double v100 = oxi[((ix+1)*oy + j0)*(oz+1)*2 + iz*2 + c];
            double v010 = oxi[((ix  )*oy + j1)*(oz+1)*2 + iz*2 + c];
            double v110 = oxi[((ix+1)*oy + j1)*(oz+1)*2 + iz*2 + c];
            double v001 = oxi[((ix  )*oy + j0)*(oz+1)*2 + (iz+1)*2 + c];
            double v101 = oxi[((ix+1)*oy + j0)*(oz+1)*2 + (iz+1)*2 + c];
            double v011 = oxi[((ix  )*oy + j1)*(oz+1)*2 + (iz+1)*2 + c];
            double v111 = oxi[((ix+1)*oy + j1)*(oz+1)*2 + (iz+1)*2 + c];
            double v00 = v000*(1-tx) + v100*tx;
            double v10 = v010*(1-tx) + v110*tx;
            double v01 = v001*(1-tx) + v101*tx;
            double v11 = v011*(1-tx) + v111*tx;
            double v0 = v00*(1-ty) + v10*ty;
            double v1 = v01*(1-ty) + v11*ty;
            xi_out[id*2 + c] = v0*(1-tz) + v1*tz;
        }
    }
    free(ox0); free(oy0); free(oz0); free(oxi);
    free(ax); free(ay); free(az);
    return 1;
}

static double dot(int n, const double *a, const double *b) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static void solve_lbfgs(Mesh *m, double *xi, const Params *P, int verbose) {
    int n = m->n_dofs;
    int nn2 = m->nnodes * 2;
    int M = P->m_lbfgs;
    int nt = P->n_threads;

    double **thr_g = (double **)malloc(nt * sizeof(double *));
    double **thr_h = (double **)malloc(nt * sizeof(double *));
    for (int t = 0; t < nt; t++) {
        thr_g[t] = (double *)malloc((size_t)nn2 * sizeof(double));
        thr_h[t] = (double *)malloc((size_t)nn2 * sizeof(double));
    }

    double *u   = (double *)malloc(n * sizeof(double));
    double *u_new = (double *)malloc(n * sizeof(double));
    double *g   = (double *)malloc(n * sizeof(double));
    double *g_new = (double *)malloc(n * sizeof(double));
    double *dir = (double *)malloc(n * sizeof(double));
    double *q   = (double *)malloc(n * sizeof(double));
    double *scale = (double *)malloc(n * sizeof(double)); /* diagonal preconditioner 1/H_ii */
    double *g_xi = (double *)malloc((size_t)nn2 * sizeof(double));
    double *g_work = (double *)malloc((size_t)nn2 * sizeof(double));
    double *h_xi = (double *)malloc((size_t)nn2 * sizeof(double));
    double *h_u  = (double *)malloc(n * sizeof(double));
    double *xi_try = (double *)malloc((size_t)nn2 * sizeof(double));

    /* L-BFGS ring buffers */
    double **S = (double **)malloc(M * sizeof(double *));
    double **Y = (double **)malloc(M * sizeof(double *));
    double *rho = (double *)calloc(M, sizeof(double));
    double *alpha = (double *)calloc(M, sizeof(double));
    for (int i = 0; i < M; i++) {
        S[i] = (double *)calloc(n, sizeof(double));
        Y[i] = (double *)calloc(n, sizeof(double));
    }

    for (int d = 0; d < n; d++) u[d] = xi[m->dof_node[d]*2 + m->dof_comp[d]];
    unpack_u(m, u, xi);

    double V = 0.0, minJ = 0.0, maxJdev = 0.0;
    int ok = eval_energy(m, xi, &V, g_xi, h_xi, &minJ, &maxJdev, nt, thr_g, thr_h);
    if (!ok) {
        fprintf(stderr, "ERROR: Initial guess has non-positive Jacobian minJ=%.6g!\n", minJ);
        exit(2);
    }
    pack_grad(m, xi, g_xi, g_work, g);
    /* Build diagonal preconditioner from h_xi (with wall/sym simplified diagonal) */
    for (int d = 0; d < n; d++) {
        double hd = h_xi[m->dof_node[d]*2 + m->dof_comp[d]];
        scale[d] = (hd > 1e-12) ? (1.0 / hd) : 1.0;
    }

    double gnorm0 = sqrt(dot(n, g, g));
    double ginf0 = 0.0;
    for (int d = 0; d < n; d++) if (fabs(g[d]) > ginf0) ginf0 = fabs(g[d]);
    if (verbose) {
        printf("  [init] ndofs=%d ntets=%ld V=%.12e |g|_2=%.3e |g|_inf=%.3e minJ=%.6f max|J-1|=%.6f\n",
               n, m->ntets, V, gnorm0, ginf0, minJ, maxJdev);
        fflush(stdout);
    }

    /* Work in preconditioned variable w = u / sqrt(scale), so H_0 = I, and grad_w = sqrt(scale)*g */
    double *sq = (double *)malloc(n * sizeof(double));
    for (int d = 0; d < n; d++) sq[d] = sqrt(scale[d]);

    int head = 0, hist = 0;
    double t0 = omp_get_wtime();
    int refresh_every = 1500;
    double best_gnorm = gnorm0;
    int stall_cnt = 0;

    for (int it = 1; it <= P->max_iter; it++) {
        double gnorm = sqrt(dot(n, g, g));
        double ginf = 0.0;
        for (int d = 0; d < n; d++) if (fabs(g[d]) > ginf) ginf = fabs(g[d]);
        if (gnorm <= P->gtol * (1.0 + gnorm0 * 0.0) || gnorm <= P->gtol) {
            if (verbose) printf("  [conv it=%d %.1fs] V=%.12e |g|_2=%.3e |g|_inf=%.3e minJ=%.6f max|J-1|=%.6f\n",
                                it-1, omp_get_wtime()-t0, V, gnorm, ginf, minJ, maxJdev);
            break;
        }

        if (gnorm < 0.99 * best_gnorm) { best_gnorm = gnorm; stall_cnt = 0; }
        else { stall_cnt++; }
        /* Periodically refresh diagonal preconditioner only when helpful */
        if (it > 1 && ((it % refresh_every == 0) || stall_cnt >= 600) && hist > 0) {
            eval_energy(m, xi, &V, g_xi, h_xi, &minJ, &maxJdev, nt, thr_g, thr_h);
            pack_grad(m, xi, g_xi, g_work, g);
            for (int d = 0; d < n; d++) {
                double hd = h_xi[m->dof_node[d]*2 + m->dof_comp[d]];
                scale[d] = (hd > 1e-12) ? (1.0 / hd) : 1.0;
                sq[d] = sqrt(scale[d]);
            }
            hist = 0; head = 0; stall_cnt = 0;
        }

        /* Two-loop recursion in scaled coordinates (gw = sq*g) */
        for (int d = 0; d < n; d++) q[d] = sq[d] * g[d];
        for (int k = 0; k < hist; k++) {
            int idx = (head - 1 - k + M) % M;
            alpha[idx] = rho[idx] * dot(n, S[idx], q);
            double a_k = alpha[idx];
            for (int d = 0; d < n; d++) q[d] -= a_k * Y[idx][d];
        }
        double gamma_k = 1.0;
        if (hist > 0) {
            int last = (head - 1 + M) % M;
            double yy = dot(n, Y[last], Y[last]);
            double sy = dot(n, S[last], Y[last]);
            if (yy > 1e-30 && sy > 0.0) gamma_k = sy / yy;
        }
        for (int d = 0; d < n; d++) dir[d] = gamma_k * q[d];
        for (int k = hist - 1; k >= 0; k--) {
            int idx = (head - 1 - k + M) % M;
            double beta = rho[idx] * dot(n, Y[idx], dir);
            double diff = alpha[idx] - beta;
            for (int d = 0; d < n; d++) dir[d] += S[idx][d] * diff;
        }
        /* Unscale direction: du = -sq * dir_w */
        double gTd = 0.0;
        for (int d = 0; d < n; d++) {
            dir[d] = -sq[d] * dir[d];
            gTd += g[d] * dir[d];
        }
        if (gTd >= 0.0 || !isfinite(gTd)) {
            /* Reset to preconditioned steepest descent */
            hist = 0; head = 0;
            gTd = 0.0;
            for (int d = 0; d < n; d++) {
                dir[d] = -scale[d] * g[d];
                gTd += g[d] * dir[d];
            }
        }

        /* Backtracking Armijo line search with strict minJ > 0 check */
        double step = 1.0;
        int ls_ok = 0;
        double V_try = 0.0, minJ_try = 0.0, maxJd_try = 0.0;
        double c1 = 1e-4;
        for (int ls = 0; ls < 50; ls++) {
            for (int d = 0; d < n; d++) u_new[d] = u[d] + step * dir[d];
            unpack_u(m, u_new, xi_try);
            int jok = eval_energy(m, xi_try, &V_try, NULL, NULL, &minJ_try, &maxJd_try, nt, thr_g, thr_h);
            if (jok && isfinite(V_try) && V_try <= V + c1 * step * gTd) {
                ls_ok = 1;
                break;
            }
            step *= 0.5;
        }
        if (!ls_ok) {
            if (hist > 0) {
                /* Retry once with steepest descent */
                hist = 0; head = 0;
                gTd = 0.0;
                for (int d = 0; d < n; d++) {
                    dir[d] = -scale[d] * g[d];
                    gTd += g[d] * dir[d];
                }
                step = 1.0;
                for (int ls = 0; ls < 50; ls++) {
                    for (int d = 0; d < n; d++) u_new[d] = u[d] + step * dir[d];
                    unpack_u(m, u_new, xi_try);
                    int jok = eval_energy(m, xi_try, &V_try, NULL, NULL, &minJ_try, &maxJd_try, nt, thr_g, thr_h);
                    if (jok && isfinite(V_try) && V_try <= V + c1 * step * gTd) {
                        ls_ok = 1;
                        break;
                    }
                    step *= 0.5;
                }
            }
            if (!ls_ok) {
                if (verbose) printf("  [stop ls fail it=%d %.1fs] V=%.12e |g|_2=%.3e minJ=%.6f max|J-1|=%.6f\n",
                                    it, omp_get_wtime()-t0, V, gnorm, minJ, maxJdev);
                break;
            }
        }

        /* Accept step and compute new gradient */
        memcpy(xi, xi_try, (size_t)nn2 * sizeof(double));
        eval_energy(m, xi, &V, g_xi, NULL, &minJ, &maxJdev, nt, thr_g, thr_h);
        pack_grad(m, xi, g_xi, g_work, g_new);

        /* Store scaled (s, y) pair */
        double sy = 0.0;
        for (int d = 0; d < n; d++) {
            double sd = (u_new[d] - u[d]) / sq[d];
            double yd = sq[d] * (g_new[d] - g[d]);
            S[head][d] = sd;
            Y[head][d] = yd;
            sy += sd * yd;
        }
        if (sy > 1e-30) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % M;
            if (hist < M) hist++;
        }
        memcpy(u, u_new, n * sizeof(double));
        memcpy(g, g_new, n * sizeof(double));

        if (verbose && (it == 1 || it % 50 == 0 || it == P->max_iter)) {
            printf("  it=%5d t=%5.1fs V=%.12e |g|_2=%.3e step=%.2e minJ=%.5f max|J-1|=%.5f\n",
                   it, omp_get_wtime()-t0, V, gnorm, step, minJ, maxJdev);
            fflush(stdout);
        }
    }

    for (int t = 0; t < nt; t++) { free(thr_g[t]); free(thr_h[t]); }
    free(thr_g); free(thr_h);
    free(u); free(u_new); free(g); free(g_new); free(dir); free(q); free(scale); free(sq);
    free(g_xi); free(g_work); free(h_xi); free(h_u); free(xi_try);
    for (int i = 0; i < M; i++) { free(S[i]); free(Y[i]); }
    free(S); free(Y); free(rho); free(alpha);
}

int main(int argc, char **argv) {
    Params P = {
        .a = 0.25, .k = 2.0 * M_PI, .delta = 0.05, .L = 6.0,
        .p_base = 0.1, .gamma = 5.0 / 3.0, .lambda_inc = 0.0,
        .sx = 2.0, .sy = 1.5, .sz = 1.5,
        .nx = 16, .ny = 32, .nz = 16,
        .full_domain = 0,
        .max_iter = 2000, .m_lbfgs = 20, .gtol = 1e-9,
        .n_threads = 4
    };
    const char *init_path = NULL;
    const char *save_path = NULL;
    const char *axis_csv = NULL;
    const char *slice_csv = NULL;
    int verbose = 1;
    int test_grad = 0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-L") && i+1<argc) P.L = atof(argv[++i]);
        else if (!strcmp(argv[i], "-delta") && i+1<argc) P.delta = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nx") && i+1<argc) P.nx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-ny") && i+1<argc) P.ny = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nz") && i+1<argc) P.nz = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-sx") && i+1<argc) P.sx = atof(argv[++i]);
        else if (!strcmp(argv[i], "-sy") && i+1<argc) P.sy = atof(argv[++i]);
        else if (!strcmp(argv[i], "-sz") && i+1<argc) P.sz = atof(argv[++i]);
        else if (!strcmp(argv[i], "-inc") && i+1<argc) P.lambda_inc = atof(argv[++i]);
        else if (!strcmp(argv[i], "-full")) P.full_domain = 1;
        else if (!strcmp(argv[i], "-maxit") && i+1<argc) P.max_iter = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-m") && i+1<argc) P.m_lbfgs = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-gtol") && i+1<argc) P.gtol = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nt") && i+1<argc) P.n_threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-init") && i+1<argc) init_path = argv[++i];
        else if (!strcmp(argv[i], "-save") && i+1<argc) save_path = argv[++i];
        else if (!strcmp(argv[i], "-axis") && i+1<argc) axis_csv = argv[++i];
        else if (!strcmp(argv[i], "-slice") && i+1<argc) slice_csv = argv[++i];
        else if (!strcmp(argv[i], "-q")) verbose = 0;
        else if (!strcmp(argv[i], "-testgrad")) test_grad = 1;
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }

    Mesh *m = create_mesh(&P);
    double *xi = (double *)calloc((size_t)m->nnodes * 2, sizeof(double));
    if (init_path && load_and_interp(init_path, m, xi)) {
        if (verbose) printf("Loaded initial guess from %s\n", init_path);
    } else {
        init_guess(m, xi);
    }
    /* Ensure exact BC consistency */
    double *u0 = (double *)malloc(m->n_dofs * sizeof(double));
    for (int d = 0; d < m->n_dofs; d++) u0[d] = xi[m->dof_node[d]*2 + m->dof_comp[d]];
    unpack_u(m, u0, xi);
    free(u0);

    if (test_grad) {
        /* Finite-difference gradient check (includes wall BC chain rule & symmetry adjoint!) */
        int nt = 1;
        double *tg[1], *th[1];
        tg[0] = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
        th[0] = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
        double *gx = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
        double *gw = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
        double *g  = (double *)malloc(m->n_dofs*sizeof(double));
        double *u  = (double *)malloc(m->n_dofs*sizeof(double));
        double *u2 = (double *)malloc(m->n_dofs*sizeof(double));
        double *xi2 = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
        for (int d = 0; d < m->n_dofs; d++) u[d] = xi[m->dof_node[d]*2 + m->dof_comp[d]];
        unpack_u(m, u, xi);
        double V0, minJ, maxJd;
        eval_energy(m, xi, &V0, gx, NULL, &minJ, &maxJd, nt, tg, th);
        pack_grad(m, xi, gx, gw, g);

        double max_rel = 0.0;
        int ntest = 30;
        for (int t = 0; t < ntest; t++) {
            int d = (t * (m->n_dofs / ntest + 1)) % m->n_dofs;
            double eps = 1e-7;
            memcpy(u2, u, m->n_dofs*sizeof(double));
            u2[d] += eps; unpack_u(m, u2, xi2);
            double Vp; eval_energy(m, xi2, &Vp, NULL, NULL, &minJ, &maxJd, nt, tg, th);
            u2[d] -= 2*eps; unpack_u(m, u2, xi2);
            double Vm; eval_energy(m, xi2, &Vm, NULL, NULL, &minJ, &maxJd, nt, tg, th);
            double fd = (Vp - Vm) / (2*eps);
            double err = fabs(fd - g[d]) / (1e-12 + fabs(fd) + fabs(g[d]));
            if (err > max_rel) max_rel = err;
            if (t < 8 || err > 1e-5) {
                int nd = m->dof_node[d];
                printf("  grad check d=%d (node %d wall=%d comp=%d): ana=%.10e fd=%.10e rel=%.2e\n",
                       d, nd, m->node_wall[nd], m->dof_comp[d], g[d], fd, err);
            }
        }
        /* Also specifically test a wall node, an x0=0 node, and a z=L/2 node */
        for (int d = 0; d < m->n_dofs; d++) {
            int nd = m->dof_node[d];
            if (m->node_wall[nd] != 0 || (nd / m->nzp) % m->ny == m->ny/2) {
                double eps = 1e-7;
                memcpy(u2, u, m->n_dofs*sizeof(double));
                u2[d] += eps; unpack_u(m, u2, xi2);
                double Vp; eval_energy(m, xi2, &Vp, NULL, NULL, &minJ, &maxJd, nt, tg, th);
                u2[d] -= 2*eps; unpack_u(m, u2, xi2);
                double Vm; eval_energy(m, xi2, &Vm, NULL, NULL, &minJ, &maxJd, nt, tg, th);
                double fd = (Vp - Vm) / (2*eps);
                double err = fabs(fd - g[d]) / (1e-12 + fabs(fd) + fabs(g[d]));
                if (err > max_rel) max_rel = err;
                printf("  special d=%d (wall=%d comp=%d k=%d): ana=%.10e fd=%.10e rel=%.2e\n",
                       d, m->node_wall[nd], m->dof_comp[d], nd%m->nzp, g[d], fd, err);
                break;
            }
        }
        printf("MAX REL GRAD ERR: %.3e\n", max_rel);
        free(tg[0]); free(th[0]); free(gx); free(gw); free(g); free(u); free(u2); free(xi2);
        free(xi); free_mesh(m);
        return 0;
    }

    printf("HKT3D: L=%.4f delta=%.4f nx=%d ny=%d nz=%d (full=%d) sx=%.2f sy=%.2f sz=%.2f inc=%.2f\n",
           P.L, P.delta, P.nx, P.ny, P.nz, P.full_domain, P.sx, P.sy, P.sz, P.lambda_inc);
    solve_lbfgs(m, xi, &P, verbose);

    /* Final diagnostics */
    double V, minJ, maxJdev;
    double *tg[1], *th[1];
    tg[0] = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
    th[0] = (double *)malloc((size_t)m->nnodes*2*sizeof(double));
    eval_energy(m, xi, &V, NULL, NULL, &minJ, &maxJdev, 1, tg, th);
    free(tg[0]); free(th[0]);

    Diag D;
    compute_diagnostics(m, xi, &D, axis_csv, slice_csv);
    printf("SUMMARY L=%.4f nx=%d ny=%d nz=%d full=%d inc=%.2f | V=%.12e minJ=%.6f max|J-1|=%.6f | "
           "j_LLS=%.6f+-%.6f j_A=%.6f+-%.6f (z0=%.6f zmid=%.6f) | "
           "J_axis=[%.6f,%.6f] dxi_x/dx0_mid=%.6f dy/dy0_mid=%.6f max_jz_glob=%.4f | "
           "dmin=(%.2e,%.2e,%.2e)\n",
           P.L, P.nx, P.ny, P.nz, P.full_domain, P.lambda_inc,
           V, minJ, maxJdev,
           D.j_mean, D.j_std, D.j_mean_A, D.j_std_A, D.j_z0_A, D.j_zmid_A,
           D.minJ_axis, D.maxJ_axis, D.dxi_x_dx0_mid, D.dy_dy0_mid, D.max_jz_global,
           D.dx0_min, D.dy0_min, D.dz0_min);

    if (save_path) save_sol(save_path, m, xi);
    free(xi);
    free_mesh(m);
    return 0;
}
