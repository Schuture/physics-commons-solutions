/*
 * Full 3+1 BSSN Einstein-scalar solver with periodic boundary conditions.
 * Supports both 2D-inhomogeneous (NZ=1, full 4D metric with all 10 components)
 * and full 3D (NZ>1) evolutions.
 * Units: kappa = 8*pi*G = 1, c = 1, m = 1 (reduced Planck mass M_pl = 1).
 *
 * Variables (NVAR = 25):
 *   0: chi
 *   1..6: gt_xx, gt_xy, gt_xz, gt_yy, gt_yz, gt_zz
 *   7: K
 *   8..13: At_xx, At_xy, At_xz, At_yy, At_yz, At_zz
 *   14..16: Gt_x, Gt_y, Gt_z
 *   17: alpha
 *   18..20: beta_x, beta_y, beta_z
 *   21..23: B_x, B_y, B_z
 *   24: phi_s (scalar field)
 *   25: Pi_s  (canonical momentum n^mu d_mu phi_s)
 *   Total NVAR = 26.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define NVAR 26
#define V_CHI   0
#define V_GT    1   /* 1..6: xx,xy,xz,yy,yz,zz */
#define V_K     7
#define V_AT    8   /* 8..13: xx,xy,xz,yy,yz,zz */
#define V_GAM   14  /* 14..16: x,y,z */
#define V_ALP   17
#define V_BET   18  /* 18..20: x,y,z */
#define V_B     21  /* 21..23: x,y,z */
#define V_PHI   24
#define V_PI    25

static const int SYM_IDX[3][3] = {
    {0, 1, 2},
    {1, 3, 4},
    {2, 4, 5}
};
static const int SYM_I[6] = {0, 0, 0, 1, 1, 2};
static const int SYM_J[6] = {0, 1, 2, 1, 2, 2};

typedef struct {
    int nx, ny, nz;
    int ntot;
    double L;
    double dx;
    double inv_dx;
    double kappa;
    /* Potential parameters:
     * pot_type == 0: monodromy (Kou et al. 2112.07626):
     *   V = (m^2 M^2 / (2 alpha_p)) * ((1 + phi^2/M^2)^alpha_p - 1)
     * pot_type == 1: quadratic + self-interaction: V = 0.5*m^2*phi^2 + 0.25*lam*phi^4
     */
    int pot_type;
    double mass, M_pot, alpha_pot;
    /* Gauge parameters:
     * 0: sync (alpha=1, beta=0)
     * 1: 1+log zero-shift: d_t alpha = -2*eta_L*alpha*(K - <K>)
     * 2: radiation gauge:  d_t alpha = -2*tau_R*alpha^2/(1+alpha^2)*(K - <K>)
     * 3: 1+log + Gamma-driver shift
     * 4: harmonic slicing zero-shift: d_t alpha = -alpha^2*(K - <K>)
     * 5: conformal 1+log zero-shift: d_t alpha = H_ref*alpha - mu_L*a_ref*alpha*(K - K_ref)
     *    (here uses K - <K> with constant-factor mu_L if H_ref=0)
     */
    int gauge_id;
    double eta_L;
    double tau_R;
    double b_G;
    double eta_G;
    double sigma_ko;
    double ko_alpha; /* optional KO coefficient for gauge vars */
    double t_end;
    double dt;
    int save_every;
    int diag_every;
} Params;

static inline int idx(const Params *p, int i, int j, int k) {
    /* periodic wrap */
    if (i < 0) i += p->nx; else if (i >= p->nx) i -= p->nx;
    if (j < 0) j += p->ny; else if (j >= p->ny) j -= p->ny;
    if (p->nz == 1) k = 0;
    else { if (k < 0) k += p->nz; else if (k >= p->nz) k -= p->nz; }
    return (i * p->ny + j) * p->nz + k;
}

static inline void potential(const Params *p, double phi, double *V, double *dV) {
    if (p->pot_type == 0) {
        double u = phi / p->M_pot;
        double w = 1.0 + u * u;
        double m2 = p->mass * p->mass;
        double M2 = p->M_pot * p->M_pot;
        *V = (m2 * M2 / (2.0 * p->alpha_pot)) * (pow(w, p->alpha_pot) - 1.0);
        *dV = m2 * phi * pow(w, p->alpha_pot - 1.0);
    } else {
        double m2 = p->mass * p->mass;
        *V = 0.5 * m2 * phi * phi + 0.25 * p->alpha_pot * phi * phi * phi * phi;
        *dV = m2 * phi + p->alpha_pot * phi * phi * phi;
    }
}

/* 4th-order centered first and second derivatives */
static inline double d1(const Params *p, const double *f, int i, int j, int k, int dir) {
    if (dir == 2 && p->nz == 1) return 0.0;
    int im2=i, im1=i, ip1=i, ip2=i;
    int jm2=j, jm1=j, jp1=j, jp2=j;
    int km2=k, km1=k, kp1=k, kp2=k;
    if (dir == 0) { im2-=2; im1-=1; ip1+=1; ip2+=2; }
    else if (dir == 1) { jm2-=2; jm1-=1; jp1+=1; jp2+=2; }
    else { km2-=2; km1-=1; kp1+=1; kp2+=2; }
    double fm2 = f[idx(p,im2,jm2,km2)];
    double fm1 = f[idx(p,im1,jm1,km1)];
    double fp1 = f[idx(p,ip1,jp1,kp1)];
    double fp2 = f[idx(p,ip2,jp2,kp2)];
    return (fm2 - 8.0*fm1 + 8.0*fp1 - fp2) * (p->inv_dx / 12.0);
}

static inline double d2_diag(const Params *p, const double *f, int i, int j, int k, int dir) {
    if (dir == 2 && p->nz == 1) return 0.0;
    int im2=i, im1=i, ip1=i, ip2=i;
    int jm2=j, jm1=j, jp1=j, jp2=j;
    int km2=k, km1=k, kp1=k, kp2=k;
    if (dir == 0) { im2-=2; im1-=1; ip1+=1; ip2+=2; }
    else if (dir == 1) { jm2-=2; jm1-=1; jp1+=1; jp2+=2; }
    else { km2-=2; km1-=1; kp1+=1; kp2+=2; }
    double fm2 = f[idx(p,im2,jm2,km2)];
    double fm1 = f[idx(p,im1,jm1,km1)];
    double f0  = f[(i*p->ny + j)*p->nz + k];
    double fp1 = f[idx(p,ip1,jp1,kp1)];
    double fp2 = f[idx(p,ip2,jp2,kp2)];
    return (-fm2 + 16.0*fm1 - 30.0*f0 + 16.0*fp1 - fp2) * (p->inv_dx * p->inv_dx / 12.0);
}

/* 4th-order mixed second derivative d_a d_b f (a != b) */
static inline double d2_mix(const Params *p, const double *f, int i, int j, int k, int a, int b) {
    if ((a == 2 || b == 2) && p->nz == 1) return 0.0;
    /* Apply 4th-order d1 in direction a to d1 in direction b (compact 16-pt or simpler exact stencil) */
    static const int off[4] = {-2, -1, 1, 2};
    static const double wt[4] = {1.0/12.0, -8.0/12.0, 8.0/12.0, -1.0/12.0};
    double sum = 0.0;
    for (int m = 0; m < 4; ++m) {
        int ii = i, jj = j, kk = k;
        if (a == 0) ii += off[m]; else if (a == 1) jj += off[m]; else kk += off[m];
        sum += wt[m] * d1(p, f, ii, jj, kk, b);
    }
    return sum * p->inv_dx;
}

/* 6th-order Kreiss-Oliger dissipation operator: (sigma/64) * sum_d h^5 d^6 f */
static inline double ko6(const Params *p, const double *f, int i, int j, int k) {
    if (p->sigma_ko == 0.0) return 0.0;
    double dsum = 0.0;
    double f0 = f[(i*p->ny + j)*p->nz + k];
    /* x */
    dsum += (f[idx(p,i-3,j,k)] - 6*f[idx(p,i-2,j,k)] + 15*f[idx(p,i-1,j,k)] - 20*f0
           + 15*f[idx(p,i+1,j,k)] - 6*f[idx(p,i+2,j,k)] + f[idx(p,i+3,j,k)]);
    /* y */
    dsum += (f[idx(p,i,j-3,k)] - 6*f[idx(p,i,j-2,k)] + 15*f[idx(p,i,j-1,k)] - 20*f0
           + 15*f[idx(p,i,j+1,k)] - 6*f[idx(p,i,j+2,k)] + f[idx(p,i,j+3,k)]);
    /* z */
    if (p->nz > 1) {
        dsum += (f[idx(p,i,j,k-3)] - 6*f[idx(p,i,j,k-2)] + 15*f[idx(p,i,j,k-1)] - 20*f0
               + 15*f[idx(p,i,j,k+1)] - 6*f[idx(p,i,j,k+2)] + f[idx(p,i,j,k+3)]);
    }
    /* Standard KO6: (-1)^(r+1) * sigma / 2^(2r) * D_+^r D_-^r / dt * dt -> +sigma/64 * d^6 f * inv_dx */
    /* Sign check: for (-1)^x = e^{i pi x/dx}, 6th diff = (-64) * f -> +sigma/64 * d^6 gives -sigma * f! */
    return (p->sigma_ko / 64.0) * p->inv_dx * dsum;
}

static inline void inv3sym(const double m[6], double inv[6], double *det_out) {
    double a=m[0], b=m[1], c=m[2], d=m[3], e=m[4], f=m[5];
    double c00 = d*f - e*e;
    double c01 = c*e - b*f;
    double c02 = b*e - c*d;
    double c11 = a*f - c*c;
    double c12 = b*c - a*e;
    double c22 = a*d - b*b;
    double det = a*c00 + b*c01 + c*c02;
    double id = 1.0 / det;
    inv[0] = c00*id; inv[1] = c01*id; inv[2] = c02*id;
    inv[3] = c11*id; inv[4] = c12*id; inv[5] = c22*id;
    if (det_out) *det_out = det;
}

/* Compute spatial average of K (volume-weighted and coordinate-weighted) */
static double avg_K_coord(const Params *p, double *const U[NVAR]) {
    double sum = 0.0;
    const double *Kp = U[V_K];
    for (int n = 0; n < p->ntot; ++n) sum += Kp[n];
    return sum / (double)p->ntot;
}

static void enforce_alg_constraints(const Params *p, double *U[NVAR]) {
    for (int n = 0; n < p->ntot; ++n) {
        double gt[6];
        for (int s = 0; s < 6; ++s) gt[s] = U[V_GT+s][n];
        double det = gt[0]*(gt[3]*gt[5] - gt[4]*gt[4])
                   - gt[1]*(gt[1]*gt[5] - gt[2]*gt[4])
                   + gt[2]*(gt[1]*gt[4] - gt[2]*gt[3]);
        double scale = pow(det, -1.0/3.0);
        for (int s = 0; s < 6; ++s) gt[s] *= scale;
        for (int s = 0; s < 6; ++s) U[V_GT+s][n] = gt[s];
        double gti[6];
        inv3sym(gt, gti, NULL);
        double trA = gti[0]*U[V_AT+0][n] + gti[3]*U[V_AT+3][n] + gti[5]*U[V_AT+5][n]
                   + 2.0*(gti[1]*U[V_AT+1][n] + gti[2]*U[V_AT+2][n] + gti[4]*U[V_AT+4][n]);
        double c = trA / 3.0;
        for (int s = 0; s < 6; ++s) U[V_AT+s][n] -= c * gt[s];
        /* Guard chi, alpha positivity */
        if (U[V_CHI][n] < 1e-12) U[V_CHI][n] = 1e-12;
        if (U[V_ALP][n] < 1e-12) U[V_ALP][n] = 1e-12;
    }
}

static void compute_rhs(const Params *p, double *const U[NVAR], double *RHS[NVAR]) {
    double Kbar = avg_K_coord(p, U);
    int nx = p->nx, ny = p->ny, nz = p->nz;
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                int n = (i * ny + j) * nz + k;
                double chi = U[V_CHI][n];
                double ichi = 1.0 / chi;
                double K = U[V_K][n];
                double alpha = U[V_ALP][n];
                double phi_s = U[V_PHI][n];
                double Pi_s = U[V_PI][n];
                double beta[3] = {U[V_BET+0][n], U[V_BET+1][n], U[V_BET+2][n]};
                double Baux[3] = {U[V_B+0][n], U[V_B+1][n], U[V_B+2][n]};
                double Gam[3]  = {U[V_GAM+0][n], U[V_GAM+1][n], U[V_GAM+2][n]};

                double gt[6], At[6], gti[6];
                for (int s = 0; s < 6; ++s) {
                    gt[s] = U[V_GT+s][n];
                    At[s] = U[V_AT+s][n];
                }
                inv3sym(gt, gti, NULL);
                double gt3[3][3], gti3[3][3], At3[3][3];
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        int s = SYM_IDX[a][b];
                        gt3[a][b] = gt[s];
                        gti3[a][b] = gti[s];
                        At3[a][b] = At[s];
                    }

                /* First derivatives */
                double d_chi[3], d_K[3], d_alp[3], d_phi[3], d_Pi[3];
                double d_bet[3][3]; /* d_bet[a][b] = d_a beta^b */
                double d_Gam[3][3]; /* d_Gam[a][b] = d_a Gamma^b */
                double d_gt[3][3][3]; /* d_gt[c][a][b] = d_c gt_{ab} */
                for (int c = 0; c < 3; ++c) {
                    d_chi[c] = d1(p, U[V_CHI], i, j, k, c);
                    d_K[c]   = d1(p, U[V_K],   i, j, k, c);
                    d_alp[c] = d1(p, U[V_ALP], i, j, k, c);
                    d_phi[c] = d1(p, U[V_PHI], i, j, k, c);
                    d_Pi[c]  = d1(p, U[V_PI],  i, j, k, c);
                    for (int b = 0; b < 3; ++b) {
                        d_bet[c][b] = d1(p, U[V_BET+b], i, j, k, c);
                        d_Gam[c][b] = d1(p, U[V_GAM+b], i, j, k, c);
                    }
                    for (int s = 0; s < 6; ++s) {
                        double val = d1(p, U[V_GT+s], i, j, k, c);
                        d_gt[c][SYM_I[s]][SYM_J[s]] = val;
                        d_gt[c][SYM_J[s]][SYM_I[s]] = val;
                    }
                }

                /* Second derivatives */
                double dd_chi[3][3], dd_alp[3][3], dd_phi[3][3];
                double dd_gt[3][3][6]; /* [a][b][s] */
                double dd_bet[3][3][3]; /* [a][b][c] = d_a d_b beta^c */
                int need_bet = (p->gauge_id == 3);
                for (int a = 0; a < 3; ++a) {
                    dd_chi[a][a] = d2_diag(p, U[V_CHI], i, j, k, a);
                    dd_alp[a][a] = d2_diag(p, U[V_ALP], i, j, k, a);
                    dd_phi[a][a] = d2_diag(p, U[V_PHI], i, j, k, a);
                    for (int s = 0; s < 6; ++s)
                        dd_gt[a][a][s] = d2_diag(p, U[V_GT+s], i, j, k, a);
                    if (need_bet) {
                        for (int c = 0; c < 3; ++c)
                            dd_bet[a][a][c] = d2_diag(p, U[V_BET+c], i, j, k, a);
                    }
                    for (int b = a+1; b < 3; ++b) {
                        double vc = d2_mix(p, U[V_CHI], i, j, k, a, b);
                        double va = d2_mix(p, U[V_ALP], i, j, k, a, b);
                        double vp = d2_mix(p, U[V_PHI], i, j, k, a, b);
                        dd_chi[a][b] = dd_chi[b][a] = vc;
                        dd_alp[a][b] = dd_alp[b][a] = va;
                        dd_phi[a][b] = dd_phi[b][a] = vp;
                        for (int s = 0; s < 6; ++s) {
                            double vg = d2_mix(p, U[V_GT+s], i, j, k, a, b);
                            dd_gt[a][b][s] = dd_gt[b][a][s] = vg;
                        }
                        if (need_bet) {
                            for (int c = 0; c < 3; ++c) {
                                double vb = d2_mix(p, U[V_BET+c], i, j, k, a, b);
                                dd_bet[a][b][c] = dd_bet[b][a][c] = vb;
                            }
                        }
                    }
                }

                /* Conformal Christoffel symbols */
                double Gtl[3][3][3]; /* Gtl[c][a][b] = tilde{Gamma}_{c, ab} */
                double Gtu[3][3][3]; /* Gtu[c][a][b] = tilde{Gamma}^c_{ab} */
                for (int c = 0; c < 3; ++c)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b)
                            Gtl[c][a][b] = 0.5 * (d_gt[a][c][b] + d_gt[b][c][a] - d_gt[c][a][b]);
                for (int c = 0; c < 3; ++c)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) {
                            double s = 0.0;
                            for (int d = 0; d < 3; ++d) s += gti3[c][d] * Gtl[d][a][b];
                            Gtu[c][a][b] = s;
                        }

                /* Physical Christoffel: Gamma^c_{ab} = Gtu^c_{ab} - (1/(2chi))(delta^c_a d_b chi + delta^c_b d_a chi - gt_{ab} gti^{cd} d_d chi) */
                double gti_dchi[3];
                for (int c = 0; c < 3; ++c) {
                    double s = 0.0;
                    for (int d = 0; d < 3; ++d) s += gti3[c][d] * d_chi[d];
                    gti_dchi[c] = s;
                }
                double PhysG[3][3][3];
                for (int c = 0; c < 3; ++c)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) {
                            double da = (c == a) ? d_chi[b] : 0.0;
                            double db = (c == b) ? d_chi[a] : 0.0;
                            PhysG[c][a][b] = Gtu[c][a][b] - 0.5 * ichi * (da + db - gt3[a][b] * gti_dchi[c]);
                        }

                /* Covariant derivatives of chi (with conformal metric) */
                double tDD_chi[3][3];
                double tlap_chi = 0.0;
                double tdchi_sq = 0.0;
                for (int a = 0; a < 3; ++a) {
                    tdchi_sq += d_chi[a] * gti_dchi[a];
                    for (int b = 0; b < 3; ++b) {
                        double s = dd_chi[a][b];
                        for (int c = 0; c < 3; ++c) s -= Gtu[c][a][b] * d_chi[c];
                        tDD_chi[a][b] = s;
                        tlap_chi += gti3[a][b] * s;
                    }
                }

                /* Ricci tensor R_{ab} = Rtilde_{ab} + Rchi_{ab} */
                double R3[3][3];
                for (int a = 0; a < 3; ++a) {
                    for (int b = a; b < 3; ++b) {
                        int sab = SYM_IDX[a][b];
                        double lap_gt = 0.0;
                        for (int l = 0; l < 3; ++l)
                            for (int m = 0; m < 3; ++m)
                                lap_gt += gti3[l][m] * dd_gt[l][m][sab];
                        double t2 = 0.0, t3 = 0.0, t4 = 0.0;
                        for (int c = 0; c < 3; ++c) {
                            t2 += 0.5 * (gt3[c][a] * d_Gam[b][c] + gt3[c][b] * d_Gam[a][c]);
                            t3 += 0.5 * Gam[c] * (Gtl[a][b][c] + Gtl[b][a][c]);
                        }
                        for (int l = 0; l < 3; ++l)
                            for (int m = 0; m < 3; ++m) {
                                double q = 0.0;
                                for (int c = 0; c < 3; ++c) {
                                    q += Gtu[c][l][a] * Gtl[b][c][m]
                                       + Gtu[c][l][b] * Gtl[a][c][m]
                                       + Gtu[c][a][m] * Gtl[c][l][b];
                                }
                                t4 += gti3[l][m] * q;
                            }
                        double Rtilde = -0.5 * lap_gt + t2 + t3 + t4;
                        double Rchi = 0.5 * ichi * (tDD_chi[a][b] + gt3[a][b] * tlap_chi)
                                    - 0.25 * ichi * ichi * (d_chi[a]*d_chi[b] + 3.0 * gt3[a][b] * tdchi_sq);
                        R3[a][b] = R3[b][a] = Rtilde + Rchi;
                    }
                }

                /* Physical DD_alpha and Laplacian of alpha */
                double DD_alp[3][3];
                double lap_alp = 0.0;
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        double s = dd_alp[a][b];
                        for (int c = 0; c < 3; ++c) s -= PhysG[c][a][b] * d_alp[c];
                        DD_alp[a][b] = s;
                        lap_alp += chi * gti3[a][b] * s;
                    }
                }

                /* Scalar field matter sources */
                double Vpot, dVpot;
                potential(p, phi_s, &Vpot, &dVpot);
                double grad_phi_sq = 0.0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        grad_phi_sq += chi * gti3[a][b] * d_phi[a] * d_phi[b];
                double rho_m = 0.5 * (Pi_s * Pi_s + grad_phi_sq) + Vpot;
                double Si[3];
                for (int a = 0; a < 3; ++a) Si[a] = -Pi_s * d_phi[a];
                double Sij[3][3];
                double fac_p = 0.5 * Pi_s * Pi_s - 0.5 * grad_phi_sq - Vpot;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        Sij[a][b] = d_phi[a] * d_phi[b] + ichi * gt3[a][b] * fac_p;
                double S_tr = 1.5 * Pi_s * Pi_s - 0.5 * grad_phi_sq - 3.0 * Vpot;

                /* Raise indices on At: At_ud[a][b] = At^a_b, At_uu[a][b] = At^{ab} */
                double At_ud[3][3], At_uu[3][3];
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        double s = 0.0;
                        for (int c = 0; c < 3; ++c) s += gti3[a][c] * At3[c][b];
                        At_ud[a][b] = s;
                    }
                double At2 = 0.0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        double s = 0.0;
                        for (int c = 0; c < 3; ++c) s += At_ud[a][c] * gti3[c][b];
                        At_uu[a][b] = s;
                        At2 += At3[a][b] * At_uu[a][b];
                    }

                double div_beta = d_bet[0][0] + d_bet[1][1] + d_bet[2][2];

                /* RHS: chi */
                double adv_chi = beta[0]*d_chi[0] + beta[1]*d_chi[1] + beta[2]*d_chi[2];
                RHS[V_CHI][n] = (2.0/3.0) * chi * (alpha * K - div_beta) + adv_chi + ko6(p, U[V_CHI], i, j, k);

                /* RHS: gt */
                for (int s = 0; s < 6; ++s) {
                    int a = SYM_I[s], b = SYM_J[s];
                    double adv = beta[0]*d_gt[0][a][b] + beta[1]*d_gt[1][a][b] + beta[2]*d_gt[2][a][b];
                    double lie = 0.0;
                    for (int c = 0; c < 3; ++c)
                        lie += gt3[a][c]*d_bet[b][c] + gt3[b][c]*d_bet[a][c];
                    lie -= (2.0/3.0) * gt3[a][b] * div_beta;
                    RHS[V_GT+s][n] = -2.0 * alpha * At3[a][b] + adv + lie + ko6(p, U[V_GT+s], i, j, k);
                }

                /* RHS: K */
                double adv_K = beta[0]*d_K[0] + beta[1]*d_K[1] + beta[2]*d_K[2];
                RHS[V_K][n] = -lap_alp + alpha * (At2 + (1.0/3.0)*K*K)
                            + 0.5 * p->kappa * alpha * (rho_m + S_tr) + adv_K + ko6(p, U[V_K], i, j, k);

                /* RHS: At */
                double Mmat[3][3], Mtr = 0.0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        Mmat[a][b] = -DD_alp[a][b] + alpha * (R3[a][b] - p->kappa * Sij[a][b]);
                        Mtr += chi * gti3[a][b] * Mmat[a][b];
                    }
                for (int s = 0; s < 6; ++s) {
                    int a = SYM_I[s], b = SYM_J[s];
                    double Mtf = chi * Mmat[a][b] - (1.0/3.0) * gt3[a][b] * Mtr;
                    double AA = 0.0;
                    for (int c = 0; c < 3; ++c) AA += At3[a][c] * At_ud[c][b];
                    double adv = 0.0;
                    for (int c = 0; c < 3; ++c) adv += beta[c] * d1(p, U[V_AT+s], i, j, k, c);
                    double lie = 0.0;
                    for (int c = 0; c < 3; ++c)
                        lie += At3[a][c]*d_bet[b][c] + At3[b][c]*d_bet[a][c];
                    lie -= (2.0/3.0) * At3[a][b] * div_beta;
                    RHS[V_AT+s][n] = Mtf + alpha * (K * At3[a][b] - 2.0 * AA) + adv + lie + ko6(p, U[V_AT+s], i, j, k);
                }

                /* RHS: Gamma^a */
                double rhs_Gam[3];
                for (int a = 0; a < 3; ++a) {
                    double t_da = 0.0, t_GA = 0.0, t_dK = 0.0, t_dchi = 0.0, t_S = 0.0;
                    double adv = 0.0, lie = 0.0, ddb1 = 0.0, ddb2 = 0.0;
                    for (int b = 0; b < 3; ++b) {
                        t_da   += -2.0 * At_uu[a][b] * d_alp[b];
                        t_dK   += gti3[a][b] * d_K[b];
                        t_dchi += At_uu[a][b] * d_chi[b];
                        t_S    += gti3[a][b] * Si[b];
                        adv    += beta[b] * d_Gam[b][a];
                        lie    += -Gam[b] * d_bet[b][a];
                        for (int c = 0; c < 3; ++c) {
                            t_GA += Gtu[a][b][c] * At_uu[b][c];
                            if (need_bet) {
                                ddb1 += gti3[b][a] * dd_bet[b][c][c];
                                ddb2 += gti3[b][c] * dd_bet[b][c][a];
                            }
                        }
                    }
                    rhs_Gam[a] = t_da + 2.0 * alpha * (t_GA - (2.0/3.0)*t_dK - 1.5*ichi*t_dchi - p->kappa*t_S)
                               + adv + lie + (2.0/3.0)*Gam[a]*div_beta + (1.0/3.0)*ddb1 + ddb2;
                    RHS[V_GAM+a][n] = rhs_Gam[a] + ko6(p, U[V_GAM+a], i, j, k);
                }

                /* RHS: Gauge */
                double adv_alp = beta[0]*d_alp[0] + beta[1]*d_alp[1] + beta[2]*d_alp[2];
                if (p->gauge_id == 0) {
                    RHS[V_ALP][n] = 0.0;
                    for (int a = 0; a < 3; ++a) { RHS[V_BET+a][n] = 0.0; RHS[V_B+a][n] = 0.0; }
                } else if (p->gauge_id == 1) {
                    RHS[V_ALP][n] = -2.0 * p->eta_L * alpha * (K - Kbar) + ko6(p, U[V_ALP], i, j, k);
                    for (int a = 0; a < 3; ++a) { RHS[V_BET+a][n] = 0.0; RHS[V_B+a][n] = 0.0; }
                } else if (p->gauge_id == 2) {
                    RHS[V_ALP][n] = -2.0 * p->tau_R * (alpha*alpha / (1.0 + alpha*alpha)) * (K - Kbar)
                                  + ko6(p, U[V_ALP], i, j, k);
                    for (int a = 0; a < 3; ++a) { RHS[V_BET+a][n] = 0.0; RHS[V_B+a][n] = 0.0; }
                } else if (p->gauge_id == 3) {
                    RHS[V_ALP][n] = -2.0 * p->eta_L * alpha * (K - Kbar) + adv_alp + ko6(p, U[V_ALP], i, j, k);
                    for (int a = 0; a < 3; ++a) {
                        RHS[V_BET+a][n] = p->b_G * Baux[a] + ko6(p, U[V_BET+a], i, j, k);
                        RHS[V_B+a][n]   = rhs_Gam[a] - p->eta_G * Baux[a] + ko6(p, U[V_B+a], i, j, k);
                    }
                } else if (p->gauge_id == 4) {
                    RHS[V_ALP][n] = -p->eta_L * alpha * alpha * (K - Kbar) + ko6(p, U[V_ALP], i, j, k);
                    for (int a = 0; a < 3; ++a) { RHS[V_BET+a][n] = 0.0; RHS[V_B+a][n] = 0.0; }
                }

                /* RHS: Scalar field */
                double adv_phi = beta[0]*d_phi[0] + beta[1]*d_phi[1] + beta[2]*d_phi[2];
                double adv_Pi  = beta[0]*d_Pi[0]  + beta[1]*d_Pi[1]  + beta[2]*d_Pi[2];
                double g_dalp_dphi = 0.0, lap_phi = 0.0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        double gam_inv = chi * gti3[a][b];
                        g_dalp_dphi += gam_inv * d_alp[a] * d_phi[b];
                        double ddp = dd_phi[a][b];
                        for (int c = 0; c < 3; ++c) ddp -= PhysG[c][a][b] * d_phi[c];
                        lap_phi += gam_inv * ddp;
                    }
                RHS[V_PHI][n] = adv_phi + alpha * Pi_s + ko6(p, U[V_PHI], i, j, k);
                RHS[V_PI][n]  = adv_Pi + g_dalp_dphi + alpha * (lap_phi + K * Pi_s - dVpot) + ko6(p, U[V_PI], i, j, k);
            }
        }
    }
}

/* Compute L2 and Linf norms of Hamiltonian & Momentum constraints */
static void compute_constraints(const Params *p, double *const U[NVAR],
                                double *H_l2, double *H_rel, double *M_l2, double *G_l2,
                                double *rho_avg, double *K_avg, double *alp_min, double *alp_max,
                                double *bet_max, double *chi_min, double *chi_max) {
    double sH2 = 0.0, sHsc2 = 0.0, sM2 = 0.0, sG2 = 0.0, srho = 0.0, sK = 0.0;
    double amin = 1e30, amax = -1e30, bmax = 0.0, cmin = 1e30, cmax = -1e30;
    int nx = p->nx, ny = p->ny, nz = p->nz;
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                int n = (i * ny + j) * nz + k;
                double chi = U[V_CHI][n], ichi = 1.0/chi;
                double K = U[V_K][n], alpha = U[V_ALP][n];
                double phi_s = U[V_PHI][n], Pi_s = U[V_PI][n];
                if (alpha < amin) amin = alpha;
                if (alpha > amax) amax = alpha;
                if (chi < cmin) cmin = chi;
                if (chi > cmax) cmax = chi;
                double bm = sqrt(U[V_BET][n]*U[V_BET][n] + U[V_BET+1][n]*U[V_BET+1][n] + U[V_BET+2][n]*U[V_BET+2][n]);
                if (bm > bmax) bmax = bm;

                double gt[6], At[6], gti[6];
                for (int s = 0; s < 6; ++s) { gt[s] = U[V_GT+s][n]; At[s] = U[V_AT+s][n]; }
                inv3sym(gt, gti, NULL);
                double gt3[3][3], gti3[3][3], At3[3][3];
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        int s = SYM_IDX[a][b];
                        gt3[a][b] = gt[s]; gti3[a][b] = gti[s]; At3[a][b] = At[s];
                    }

                double d_chi[3], d_K[3], d_phi[3], d_gt[3][3][3], d_At[3][3][3], d_Gam[3][3];
                for (int c = 0; c < 3; ++c) {
                    d_chi[c] = d1(p, U[V_CHI], i, j, k, c);
                    d_K[c]   = d1(p, U[V_K],   i, j, k, c);
                    d_phi[c] = d1(p, U[V_PHI], i, j, k, c);
                    for (int b = 0; b < 3; ++b) d_Gam[c][b] = d1(p, U[V_GAM+b], i, j, k, c);
                    for (int s = 0; s < 6; ++s) {
                        double vg = d1(p, U[V_GT+s], i, j, k, c);
                        double va = d1(p, U[V_AT+s], i, j, k, c);
                        d_gt[c][SYM_I[s]][SYM_J[s]] = d_gt[c][SYM_J[s]][SYM_I[s]] = vg;
                        d_At[c][SYM_I[s]][SYM_J[s]] = d_At[c][SYM_J[s]][SYM_I[s]] = va;
                    }
                }
                double dd_chi[3][3], dd_gt[3][3][6];
                for (int a = 0; a < 3; ++a) {
                    dd_chi[a][a] = d2_diag(p, U[V_CHI], i, j, k, a);
                    for (int s = 0; s < 6; ++s) dd_gt[a][a][s] = d2_diag(p, U[V_GT+s], i, j, k, a);
                    for (int b = a+1; b < 3; ++b) {
                        dd_chi[a][b] = dd_chi[b][a] = d2_mix(p, U[V_CHI], i, j, k, a, b);
                        for (int s = 0; s < 6; ++s) dd_gt[a][b][s] = dd_gt[b][a][s] = d2_mix(p, U[V_GT+s], i, j, k, a, b);
                    }
                }
                double Gtl[3][3][3], Gtu[3][3][3], G_calc[3] = {0,0,0};
                for (int c=0;c<3;++c) for (int a=0;a<3;++a) for (int b=0;b<3;++b)
                    Gtl[c][a][b] = 0.5*(d_gt[a][c][b] + d_gt[b][c][a] - d_gt[c][a][b]);
                for (int c=0;c<3;++c) for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                    double s=0.0; for (int d=0;d<3;++d) s += gti3[c][d]*Gtl[d][a][b];
                    Gtu[c][a][b] = s;
                }
                for (int c=0;c<3;++c) for (int a=0;a<3;++a) for (int b=0;b<3;++b)
                    G_calc[c] += gti3[a][b]*Gtu[c][a][b];
                for (int c=0;c<3;++c) {
                    double dg = G_calc[c] - U[V_GAM+c][n];
                    sG2 += dg*dg;
                }
                double gti_dchi[3] = {0,0,0}, tdchi_sq = 0.0, tlap_chi = 0.0;
                for (int c=0;c<3;++c) for (int d=0;d<3;++d) gti_dchi[c] += gti3[c][d]*d_chi[d];
                for (int a=0;a<3;++a) {
                    tdchi_sq += d_chi[a]*gti_dchi[a];
                    for (int b=0;b<3;++b) {
                        double s = dd_chi[a][b];
                        for (int c=0;c<3;++c) s -= Gtu[c][a][b]*d_chi[c];
                        tlap_chi += gti3[a][b]*s;
                    }
                }
                double Rsc = 0.0;
                double Gam[3] = {U[V_GAM][n], U[V_GAM+1][n], U[V_GAM+2][n]};
                for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                    int sab = SYM_IDX[a][b];
                    double lap_gt=0.0, t2=0.0, t3=0.0, t4=0.0;
                    for (int l=0;l<3;++l) for (int m=0;m<3;++m) lap_gt += gti3[l][m]*dd_gt[l][m][sab];
                    for (int c=0;c<3;++c) {
                        t2 += 0.5*(gt3[c][a]*d_Gam[b][c] + gt3[c][b]*d_Gam[a][c]);
                        t3 += 0.5*Gam[c]*(Gtl[a][b][c] + Gtl[b][a][c]);
                    }
                    for (int l=0;l<3;++l) for (int m=0;m<3;++m) {
                        double q=0.0;
                        for (int c=0;c<3;++c) q += Gtu[c][l][a]*Gtl[b][c][m] + Gtu[c][l][b]*Gtl[a][c][m] + Gtu[c][a][m]*Gtl[c][l][b];
                        t4 += gti3[l][m]*q;
                    }
                    double Rt = -0.5*lap_gt + t2 + t3 + t4;
                    double tDD = dd_chi[a][b];
                    for (int c=0;c<3;++c) tDD -= Gtu[c][a][b]*d_chi[c];
                    double Rc = 0.5*ichi*(tDD + gt3[a][b]*tlap_chi) - 0.25*ichi*ichi*(d_chi[a]*d_chi[b] + 3.0*gt3[a][b]*tdchi_sq);
                    Rsc += chi * gti3[a][b] * (Rt + Rc);
                }
                double At_ud[3][3], At_uu[3][3];
                for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                    double s=0; for (int c=0;c<3;++c) s += gti3[a][c]*At3[c][b];
                    At_ud[a][b] = s;
                }
                double At2 = 0.0;
                for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                    double s=0; for (int c=0;c<3;++c) s += At_ud[a][c]*gti3[c][b];
                    At_uu[a][b] = s; At2 += At3[a][b]*At_uu[a][b];
                }
                double Vpot, dVpot, grad_phi_sq = 0.0;
                potential(p, phi_s, &Vpot, &dVpot);
                for (int a=0;a<3;++a) for (int b=0;b<3;++b) grad_phi_sq += chi*gti3[a][b]*d_phi[a]*d_phi[b];
                double rho_m = 0.5*(Pi_s*Pi_s + grad_phi_sq) + Vpot;
                double Ham = Rsc + (2.0/3.0)*K*K - At2 - 2.0*p->kappa*rho_m;
                double Hsc = Rsc*Rsc + ((2.0/3.0)*K*K)*((2.0/3.0)*K*K) + At2*At2 + (2.0*p->kappa*rho_m)*(2.0*p->kappa*rho_m);
                sH2 += Ham*Ham; sHsc2 += Hsc;
                srho += rho_m; sK += K;

                /* Momentum constraint M_a = tilde D_b At^b_a - (3/2) At^b_a d_b(chi)/chi - (2/3) d_a K - kappa S_a */
                /* Note: tilde D_b At^b_a = gti^{bc}(d_b At_{ca} - Gtu^d_{bc} At_{da} - Gtu^d_{ba} At_{cd}) */
                double Ma[3];
                for (int a=0;a<3;++a) {
                    double divA = 0.0, dchiA = 0.0;
                    for (int b=0;b<3;++b) {
                        dchiA += At_ud[b][a] * d_chi[b];
                        for (int c=0;c<3;++c) {
                            double term = d_At[b][c][a];
                            for (int d=0;d<3;++d) term -= Gtu[d][b][c]*At3[d][a] + Gtu[d][b][a]*At3[c][d];
                            divA += gti3[b][c] * term;
                        }
                    }
                    double Sa = -Pi_s * d_phi[a];
                    Ma[a] = divA - 1.5*ichi*dchiA - (2.0/3.0)*d_K[a] - p->kappa*Sa;
                }
                for (int a=0;a<3;++a) for (int b=0;b<3;++b) sM2 += chi*gti3[a][b]*Ma[a]*Ma[b];
            }
        }
    }
    double N = (double)p->ntot;
    *H_l2 = sqrt(sH2 / N);
    *H_rel = sqrt(sH2 / (sHsc2 + 1e-30));
    *M_l2 = sqrt(sM2 / N);
    *G_l2 = sqrt(sG2 / N);
    *rho_avg = srho / N;
    *K_avg = sK / N;
    *alp_min = amin; *alp_max = amax; *bet_max = bmax; *chi_min = cmin; *chi_max = cmax;
}

/* Save 10 physical 4D metric components g_{mu nu} (single precision or double precision!)
 * Order: g00, g01, g02, g03, g11, g12, g13, g22, g23, g33, plus phi_s, Pi_s, chi, K, alpha (15 floats/doubles).
 * Save full state needed for metric, geodesic tracing, York TT, metric-TT, and At-TT!
 * Save double precision (exact) for: t, g00..g33 (10), alpha (1), beta (3), K (1), At (6), phi_s (1), Pi_s (1) -> 23 doubles?
 * Actually from (chi, gt[6], alpha, beta[3]) we can reconstruct g_{mu nu} EXACTLY, and with (K, At[6], phi_s, Pi_s) we have everything (18 doubles)!
 */
static void write_snapshot(FILE *fp, double t, const Params *p, double *const U[NVAR]) {
    fwrite(&t, sizeof(double), 1, fp);
    /* Write 19 fields: chi(0), gt(1..6), K(7), At(8..13), alpha(17), beta(18..20), phi_s(24), Pi_s(25) -> 20 fields! */
    static const int SAVE_IDX[20] = {0,1,2,3,4,5,6, 7, 8,9,10,11,12,13, 17, 18,19,20, 24,25};
    for (int s = 0; s < 20; ++s) {
        fwrite(U[SAVE_IDX[s]], sizeof(double), (size_t)p->ntot, fp);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s params.txt init.bin out.bin [diag.txt]\n", argv[0]);
        return 1;
    }
    Params p;
    memset(&p, 0, sizeof(p));
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("params"); return 1; }
    char key[64];
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "nx") == 0) fscanf(fp, "%d", &p.nx);
        else if (strcmp(key, "ny") == 0) fscanf(fp, "%d", &p.ny);
        else if (strcmp(key, "nz") == 0) fscanf(fp, "%d", &p.nz);
        else if (strcmp(key, "L") == 0) fscanf(fp, "%lf", &p.L);
        else if (strcmp(key, "kappa") == 0) fscanf(fp, "%lf", &p.kappa);
        else if (strcmp(key, "pot_type") == 0) fscanf(fp, "%d", &p.pot_type);
        else if (strcmp(key, "mass") == 0) fscanf(fp, "%lf", &p.mass);
        else if (strcmp(key, "M_pot") == 0) fscanf(fp, "%lf", &p.M_pot);
        else if (strcmp(key, "alpha_pot") == 0) fscanf(fp, "%lf", &p.alpha_pot);
        else if (strcmp(key, "gauge_id") == 0) fscanf(fp, "%d", &p.gauge_id);
        else if (strcmp(key, "eta_L") == 0) fscanf(fp, "%lf", &p.eta_L);
        else if (strcmp(key, "tau_R") == 0) fscanf(fp, "%lf", &p.tau_R);
        else if (strcmp(key, "b_G") == 0) fscanf(fp, "%lf", &p.b_G);
        else if (strcmp(key, "eta_G") == 0) fscanf(fp, "%lf", &p.eta_G);
        else if (strcmp(key, "sigma_ko") == 0) fscanf(fp, "%lf", &p.sigma_ko);
        else if (strcmp(key, "t_end") == 0) fscanf(fp, "%lf", &p.t_end);
        else if (strcmp(key, "dt") == 0) fscanf(fp, "%lf", &p.dt);
        else if (strcmp(key, "save_every") == 0) fscanf(fp, "%d", &p.save_every);
        else if (strcmp(key, "diag_every") == 0) fscanf(fp, "%d", &p.diag_every);
        else { double dummy; fscanf(fp, "%lf", &dummy); }
    }
    fclose(fp);
    p.ntot = p.nx * p.ny * p.nz;
    p.dx = p.L / (double)p.nx;
    p.inv_dx = 1.0 / p.dx;

    double *U[NVAR], *Ut[NVAR], *k1[NVAR], *k2[NVAR], *k3[NVAR], *k4[NVAR];
    for (int v = 0; v < NVAR; ++v) {
        U[v]  = (double*)calloc((size_t)p.ntot, sizeof(double));
        Ut[v] = (double*)calloc((size_t)p.ntot, sizeof(double));
        k1[v] = (double*)calloc((size_t)p.ntot, sizeof(double));
        k2[v] = (double*)calloc((size_t)p.ntot, sizeof(double));
        k3[v] = (double*)calloc((size_t)p.ntot, sizeof(double));
        k4[v] = (double*)calloc((size_t)p.ntot, sizeof(double));
    }

    FILE *fi = fopen(argv[2], "rb");
    if (!fi) { perror("init.bin"); return 1; }
    for (int v = 0; v < NVAR; ++v) {
        size_t nr = fread(U[v], sizeof(double), (size_t)p.ntot, fi);
        if (nr != (size_t)p.ntot) {
            fprintf(stderr, "short read var %d: got %zu expected %d\n", v, nr, p.ntot);
            return 1;
        }
    }
    fclose(fi);

    FILE *fo = fopen(argv[3], "wb");
    if (!fo) { perror("out.bin"); return 1; }
    /* Header: nx, ny, nz, L, dt_save_flag(0), n_fields(20), n_steps_saved placeholder */
    int hdr[5] = {p.nx, p.ny, p.nz, 20, 0};
    fwrite(hdr, sizeof(int), 5, fo);
    fwrite(&p.L, sizeof(double), 1, fo);

    FILE *fd = (argc >= 5) ? fopen(argv[4], "w") : stdout;
    fprintf(fd, "# step t H_l2 H_rel M_l2 G_l2 rho_avg K_avg alp_min alp_max bet_max chi_min chi_max\n");

    int nsteps = (int)llround(p.t_end / p.dt);
    int nsaved = 0;
    double dt = p.dt;

    /* Initial diagnostics and snapshot */
    double H_l2, H_rel, M_l2, G_l2, rho_avg, K_avg, amin, amax, bmax, cmin, cmax;
    compute_constraints(&p, U, &H_l2, &H_rel, &M_l2, &G_l2, &rho_avg, &K_avg, &amin, &amax, &bmax, &cmin, &cmax);
    fprintf(fd, "%d %.8f %.6e %.6e %.6e %.6e %.8e %.8e %.6f %.6f %.6e %.6f %.6f\n",
            0, 0.0, H_l2, H_rel, M_l2, G_l2, rho_avg, K_avg, amin, amax, bmax, cmin, cmax);
    fflush(fd);
    write_snapshot(fo, 0.0, &p, U);
    nsaved++;

    for (int step = 1; step <= nsteps; ++step) {
        compute_rhs(&p, U, k1);
        for (int v = 0; v < NVAR; ++v)
            for (int n = 0; n < p.ntot; ++n) Ut[v][n] = U[v][n] + 0.5*dt*k1[v][n];
        enforce_alg_constraints(&p, Ut);

        compute_rhs(&p, Ut, k2);
        for (int v = 0; v < NVAR; ++v)
            for (int n = 0; n < p.ntot; ++n) Ut[v][n] = U[v][n] + 0.5*dt*k2[v][n];
        enforce_alg_constraints(&p, Ut);

        compute_rhs(&p, Ut, k3);
        for (int v = 0; v < NVAR; ++v)
            for (int n = 0; n < p.ntot; ++n) Ut[v][n] = U[v][n] + dt*k3[v][n];
        enforce_alg_constraints(&p, Ut);

        compute_rhs(&p, Ut, k4);
        for (int v = 0; v < NVAR; ++v)
            for (int n = 0; n < p.ntot; ++n)
                U[v][n] += (dt/6.0)*(k1[v][n] + 2.0*k2[v][n] + 2.0*k3[v][n] + k4[v][n]);
        enforce_alg_constraints(&p, U);

        double t = step * dt;
        int bad = 0;
        for (int n = 0; n < p.ntot; ++n)
            if (!isfinite(U[V_CHI][n]) || !isfinite(U[V_K][n]) || !isfinite(U[V_PHI][n])) { bad = 1; break; }
        if (bad) {
            fprintf(stderr, "BLOWUP at step %d t=%.6f\n", step, t);
            break;
        }
        if (step % p.diag_every == 0 || step == nsteps) {
            compute_constraints(&p, U, &H_l2, &H_rel, &M_l2, &G_l2, &rho_avg, &K_avg, &amin, &amax, &bmax, &cmin, &cmax);
            fprintf(fd, "%d %.8f %.6e %.6e %.6e %.6e %.8e %.8e %.6f %.6f %.6e %.6f %.6f\n",
                    step, t, H_l2, H_rel, M_l2, G_l2, rho_avg, K_avg, amin, amax, bmax, cmin, cmax);
            fflush(fd);
        }
        if (step % p.save_every == 0 || step == nsteps) {
            write_snapshot(fo, t, &p, U);
            nsaved++;
        }
    }

    /* Update nsaved in header */
    fseek(fo, 4 * (long)sizeof(int), SEEK_SET);
    fwrite(&nsaved, sizeof(int), 1, fo);
    fclose(fo);
    if (fd != stdout) fclose(fd);

    for (int v = 0; v < NVAR; ++v) {
        free(U[v]); free(Ut[v]); free(k1[v]); free(k2[v]); free(k3[v]); free(k4[v]);
    }
    fprintf(stderr, "Done: saved %d snapshots (nsteps=%d)\n", nsaved, nsteps);
    return 0;
}
