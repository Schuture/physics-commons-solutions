/*
 * mgo_sbe.c -- Single-threaded exact multi-band Semiconductor Bloch Equation (SBE)
 * solver for rocksalt MgO (4-band: O 2p_xyz + Mg 3s; 7-band: + Mg 3p_xyz).
 *
 * Units: Hartree atomic units (hbar = m_e = e = 1).
 *   1 Hartree = 27.211386245988 eV
 *   1 Bohr    = 0.529177210903 A
 *   1 fs      = 41.341373335 a.u.
 *   1 V/A     = 1 / 51.4220674763 a.u.
 *
 * Modes:
 *   0 = FULL      : exact Peierls/orbital-basis multi-band density matrix with
 *                   gauge-invariant Lindblad interband dephasing (V-C, and optionally
 *                   intra-C between non-degenerate CBs).
 *   1 = UNDRESSED : exact dressing-removed control in the instantaneous eigenbasis:
 *                   retains exact intraband acceleration k(t) = k0 + A(t), exact
 *                   field-free band energies eps_n(k(t)) + eg_shift, and exact
 *                   field-free interband dipoles d_cv(k(t)), setting VB population=1,
 *                   CB population=0, and dropping all VB-CB Rabi/Stark/depletion
 *                   feedback and all non-degenerate CB-CB / VB-VB Floquet couplings.
 *                   (Equivalently, linearized field-free-band Keldysh-Vampa SFA.)
 *   2 = ADIABATIC : same linearized interband evolution as UNDRESSED, except the
 *                   transition energies are replaced by the instantaneous eigenvalues
 *                   of H_0(k(t)) - F(t).d(k(t)) (isolating instantaneous AC Stark
 *                   shifting from depletion, intraband current, and Floquet resonances).
 *   3 = NO_VC_FB  : keeps full CB-CB and VB-VB couplings inside the linear VB-CB
 *                   coherence X (freezes f_v=1, f_c=0, no VB-CB Rabi feedback/Stark),
 *                   isolating CB-CB Floquet hybridization from VB-CB dressing!
 *
 * Usage:
 *   mgo_sbe <mode_str>
 * Reads job lines from stdin or CLI args; see main().
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double EV = 27.211386245988;
static const double BOHR = 0.529177210903;
static const double FS = 41.341373335;
static const double A_LAT = 4.212 / 0.529177210903; /* 7.959528 a.u. */

#define MAXB 7

typedef double complex cplx;

typedef struct {
    int nband;      /* 4 or 7 */
    double ep, vpp_s_OO, vpp_p_OO;
    double es, vss_Mg, vsp_OMg;
    double ep_Mg, vpp_s_Mg, vpp_p_Mg;
    double vpp_s_OMg, vpp_p_OMg, vsp_Mg;
} MgOParams;

/* Fast cyclic Jacobi eigensolver for Hermitian n x n matrix (n <= 7).
 * Returns eigenvalues sorted ascending in eval[0..n-1] and eigenvectors as
 * columns of evec[row][col] (H * v = lambda * v).
 * Uses complex Givens rotations (exact for Hermitian matrices). */
static void herm_eigh(int n, const cplx H_in[MAXB][MAXB], double eval[MAXB], cplx evec[MAXB][MAXB]) {
    if (n == 2) {
        double a = creal(H_in[0][0]), d = creal(H_in[1][1]);
        cplx b = H_in[0][1];
        double r = cabs(b);
        double mid = 0.5 * (a + d), dif = 0.5 * (d - a);
        double rad = sqrt(dif * dif + r * r);
        eval[0] = mid - rad;
        eval[1] = mid + rad;
        if (r < 1e-15) {
            if (a <= d) {
                evec[0][0] = 1.0; evec[1][0] = 0.0;
                evec[0][1] = 0.0; evec[1][1] = 1.0;
            } else {
                evec[0][0] = 0.0; evec[1][0] = 1.0;
                evec[0][1] = 1.0; evec[1][1] = 0.0;
            }
        } else {
            double theta = 0.5 * atan2(r, dif); /* dif >= 0 => small angle */
            double c = cos(theta), s = sin(theta);
            cplx ph = b / r;
            /* Check H * v0 = (mid - rad) * v0: v0 = [c, -s*conj(ph)]?
             * (a - mid + rad)*c + b*(-s*conj(ph)) = (rad - dif)*c - r*s.
             * With tan(2t)=r/dif: cos(2t)=dif/rad, sin(2t)=r/rad.
             * (rad-dif)*c - r*s = rad*((1-cos2t)c - sin2t*s) = rad*(2s^2 c - 2s c^2)... flip s:
             * (a - mid + rad)*(-s*ph) + b*c = (-s*ph)*(rad - dif) + r*ph*c = ph*rad*(c sin2t - s(1-cos2t))
             * = ph*rad*(2 s c^2 - 2 s^3)? Wait: test v0 = [c, -s*conj(ph)] with theta = 0.5*atan2(r, dif):
             *   First row: (mid-dif)*c - r*s = mid*c - (dif*c + r*s) = mid*c - rad*(cos2t c + sin2t s) = (mid-rad)*c!
             *   Second row: r*conj(ph)*c - (mid+dif)*s*conj(ph) = conj(ph)*[-mid*s + (r*c - dif*s)]
             *               = conj(ph)*[-mid*s + rad*sin(2t-t)] = conj(ph)*(-mid + rad)*s = (mid-rad)*(-s*conj(ph))! EXACT! */
            evec[0][0] = c;              evec[0][1] = s * ph;
            evec[1][0] = -s * conj(ph);  evec[1][1] = c;
        }
        return;
    }
    cplx A[MAXB][MAXB];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[i][j] = H_in[i][j];
            evec[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sweep = 0; sweep < 35; sweep++) {
        double off = 0.0;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                off += creal(A[p][q]) * creal(A[p][q]) + cimag(A[p][q]) * cimag(A[p][q]);
            }
        }
        if (off < 1e-28) break;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                cplx apq = A[p][q];
                double mag = cabs(apq);
                if (mag < 1e-15) continue;
                cplx phase = apq / mag; /* A[p][q] = mag * phase */
                double app = creal(A[p][p]);
                double aqq = creal(A[q][q]);
                double diff = aqq - app;
                double t;
                if (fabs(diff) < 1e-15 * mag) {
                    t = 1.0;
                } else {
                    double tau = diff / (2.0 * mag);
                    t = (tau >= 0.0) ? 1.0 / (tau + sqrt(1.0 + tau * tau))
                                     : -1.0 / (-tau + sqrt(1.0 + tau * tau));
                }
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                /* Unitary G on indices (p,q): G = [[c, s*conj(phase)], [-s*phase, c]]
                 * Transform A <- G^H A G, V <- V G.
                 * Wait: check (G^H A G)_{p,q} = c^2 apq - s^2 phase^2 conj(apq) + c s phase (aqq - app)
                 * Let G = [[c, -s*phase], [s*conj(phase), c]]:
                 * Wait: compute with u = s*phase: G = [[c, u], [-conj(u), c]].
                 * (G^H)_{p} = [c, -u], (G^H)_{q} = [conj(u), c].
                 * (G^H A G)_{pq} = c*(c*apq + u*aqq) - u*(c*app + u*conj(apq))
                 * Since conj(apq) = mag*conj(phase), u*conj(apq) = s*mag!
                 * = c^2 mag phase + c s phase (aqq - app) - s^2 mag phase = phase*(mag*(c^2-s^2) + c s (aqq-app)).
                 * Want mag*(c^2-s^2) + c s (aqq-app) = 0 => (1-t^2)/(1+t^2) + 2t tau/(1+t^2) = 0 => t^2 - 2 tau t - 1 = 0!
                 * Wait: t^2 - 2 tau t - 1 = 0 has root tau - sqrt(tau^2+1), opposite sign!
                 * So flip sign of u: G = [[c, -s*phase], [s*conj(phase), c]] -> check!
                 * (G^H)_p = [c, s*phase], (G)_q = [-s*phase, c].
                 * (G^H A G)_{pq} = c*(c*apq - s*phase*app) + s*phase*(c*aqq - s*phase*conj(apq))
                 *                = phase * (c^2*mag + c*s*(aqq - app) - s^2*mag).
                 * With t^2 + 2*tau*t - 1 = 0 => (1 - t^2) + 2*tau*t = 0 => EXACT ZERO! */
                cplx g_pq = s * phase;
                cplx g_qp = -s * conj(phase);
                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) continue;
                    cplx arp = A[r][p];
                    cplx arq = A[r][q];
                    A[r][p] = c * arp + g_qp * arq;
                    A[p][r] = conj(A[r][p]);
                    A[r][q] = g_pq * arp + c * arq;
                    A[q][r] = conj(A[r][q]);
                }
                A[p][p] = app - t * mag;
                A[q][q] = aqq + t * mag;
                A[p][q] = 0.0;
                A[q][p] = 0.0;
                for (int r = 0; r < n; r++) {
                    cplx vrp = evec[r][p];
                    cplx vrq = evec[r][q];
                    evec[r][p] = c * vrp + g_qp * vrq;
                    evec[r][q] = g_pq * vrp + c * vrq;
                }
            }
        }
    }
    for (int i = 0; i < n; i++) eval[i] = creal(A[i][i]);
    /* Sort ascending */
    for (int i = 0; i < n - 1; i++) {
        int m = i;
        for (int j = i + 1; j < n; j++) if (eval[j] < eval[m]) m = j;
        if (m != i) {
            double tmp = eval[i]; eval[i] = eval[m]; eval[m] = tmp;
            for (int r = 0; r < n; r++) {
                cplx ct = evec[r][i]; evec[r][i] = evec[r][m]; evec[r][m] = ct;
            }
        }
    }
}

static void build_H(double kx, double ky, double kz, const MgOParams *p, cplx H[MAXB][MAXB]) {
    int nb = p->nband;
    double hA = 0.5 * A_LAT;
    double cx = cos(kx * hA), cy = cos(ky * hA), cz = cos(kz * hA);
    double sx = sin(kx * hA), sy = sin(ky * hA), sz = sin(kz * hA);
    for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) H[i][j] = 0.0;

    double ep = p->ep, vps = p->vpp_s_OO, vpp = p->vpp_p_OO;
    double cxy = -2.0 * (vps - vpp);
    double vsp = p->vsp_OMg;
    if (nb == 2) {
        /* Exact (ky=kz=0) [O px, Mg s] 2-band slice of 4-band MgO */
        H[0][0] = ep + 4.0 * (vps + vpp) * cx + 4.0 * vpp;
        H[1][1] = p->es + 4.0 * p->vss_Mg * (2.0 * cx + 1.0);
        H[0][1] = 2.0 * I * vsp * sx; H[1][0] = -2.0 * I * vsp * sx;
        return;
    }
    if (nb == 3) {
        /* Exact (kz=0) [O px, O py, Mg s] 3-band slice of 4-band MgO */
        H[0][0] = ep + 2.0 * (vps + vpp) * cx * (cy + 1.0) + 4.0 * vpp * cy;
        H[1][1] = ep + 2.0 * (vps + vpp) * cy * (cx + 1.0) + 4.0 * vpp * cx;
        H[0][1] = H[1][0] = cxy * sx * sy;
        H[2][2] = p->es + 4.0 * p->vss_Mg * (cx * cy + cy + cx);
        H[0][2] = 2.0 * I * vsp * sx; H[2][0] = -2.0 * I * vsp * sx;
        H[1][2] = 2.0 * I * vsp * sy; H[2][1] = -2.0 * I * vsp * sy;
        return;
    }
    H[0][0] = ep + 2.0 * (vps + vpp) * cx * (cy + cz) + 4.0 * vpp * cy * cz;
    H[1][1] = ep + 2.0 * (vps + vpp) * cy * (cx + cz) + 4.0 * vpp * cx * cz;
    H[2][2] = ep + 2.0 * (vps + vpp) * cz * (cx + cy) + 4.0 * vpp * cx * cy;
    H[0][1] = H[1][0] = cxy * sx * sy;
    H[0][2] = H[2][0] = cxy * sx * sz;
    H[1][2] = H[2][1] = cxy * sy * sz;

    H[3][3] = p->es + 4.0 * p->vss_Mg * (cx * cy + cy * cz + cz * cx);
    H[0][3] = 2.0 * I * vsp * sx; H[3][0] = -2.0 * I * vsp * sx;
    H[1][3] = 2.0 * I * vsp * sy; H[3][1] = -2.0 * I * vsp * sy;
    H[2][3] = 2.0 * I * vsp * sz; H[3][2] = -2.0 * I * vsp * sz;

    if (nb == 7) {
        double epm = p->ep_Mg, vpsm = p->vpp_s_Mg, vppm = p->vpp_p_Mg;
        H[4][4] = epm + 2.0 * (vpsm + vppm) * cx * (cy + cz) + 4.0 * vppm * cy * cz;
        H[5][5] = epm + 2.0 * (vpsm + vppm) * cy * (cx + cz) + 4.0 * vppm * cx * cz;
        H[6][6] = epm + 2.0 * (vpsm + vppm) * cz * (cx + cy) + 4.0 * vppm * cx * cy;
        double cmxy = -2.0 * (vpsm - vppm);
        H[4][5] = H[5][4] = cmxy * sx * sy;
        H[4][6] = H[6][4] = cmxy * sx * sz;
        H[5][6] = H[6][5] = cmxy * sy * sz;

        double vsom = p->vpp_s_OMg, vpom = p->vpp_p_OMg;
        H[0][4] = H[4][0] = 2.0 * vsom * cx + 2.0 * vpom * (cy + cz);
        H[1][5] = H[5][1] = 2.0 * vsom * cy + 2.0 * vpom * (cx + cz);
        H[2][6] = H[6][2] = 2.0 * vsom * cz + 2.0 * vpom * (cx + cy);

        double s2v = 2.0 * sqrt(2.0) * p->vsp_Mg;
        H[3][4] = I * s2v * sx * (cy + cz); H[4][3] = conj(H[3][4]);
        H[3][5] = I * s2v * sy * (cx + cz); H[5][3] = conj(H[3][5]);
        H[3][6] = I * s2v * sz * (cx + cy); H[6][3] = conj(H[3][6]);
    }
}

/* Analytic derivative dH/dk_par = cos(phi) dH/dkx + sin(phi) dH/dky (exact!) */
static void build_dH_par(double kx, double ky, double kz, double cphi, double sphi,
                         const MgOParams *p, cplx dH[MAXB][MAXB]) {
    int nb = p->nband;
    double hA = 0.5 * A_LAT;
    double cx = cos(kx * hA), cy = cos(ky * hA), cz = cos(kz * hA);
    double sx = sin(kx * hA), sy = sin(ky * hA), sz = sin(kz * hA);
    double dcx = -hA * sx * cphi, dcy = -hA * sy * sphi;
    double dsx =  hA * cx * cphi, dsy =  hA * cy * sphi;
    for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) dH[i][j] = 0.0;

    double vps = p->vpp_s_OO, vpp = p->vpp_p_OO;
    double cxy = -2.0 * (vps - vpp);
    double vsp = p->vsp_OMg;
    if (nb == 2) {
        dH[0][0] = 4.0 * (vps + vpp) * dcx;
        dH[1][1] = 8.0 * p->vss_Mg * dcx;
        dH[0][1] = 2.0 * I * vsp * dsx; dH[1][0] = -2.0 * I * vsp * dsx;
        return;
    }
    if (nb == 3) {
        dH[0][0] = 2.0 * (vps + vpp) * (dcx * (cy + 1.0) + cx * dcy) + 4.0 * vpp * dcy;
        dH[1][1] = 2.0 * (vps + vpp) * (dcy * (cx + 1.0) + cy * dcx) + 4.0 * vpp * dcx;
        dH[0][1] = dH[1][0] = cxy * (dsx * sy + sx * dsy);
        dH[2][2] = 4.0 * p->vss_Mg * (dcx * cy + cx * dcy + dcy + dcx);
        dH[0][2] = 2.0 * I * vsp * dsx; dH[2][0] = -2.0 * I * vsp * dsx;
        dH[1][2] = 2.0 * I * vsp * dsy; dH[2][1] = -2.0 * I * vsp * dsy;
        return;
    }
    dH[0][0] = 2.0 * (vps + vpp) * (dcx * (cy + cz) + cx * dcy) + 4.0 * vpp * dcy * cz;
    dH[1][1] = 2.0 * (vps + vpp) * (dcy * (cx + cz) + cy * dcx) + 4.0 * vpp * dcx * cz;
    dH[2][2] = 2.0 * (vps + vpp) * cz * (dcx + dcy) + 4.0 * vpp * (dcx * cy + cx * dcy);
    dH[0][1] = dH[1][0] = cxy * (dsx * sy + sx * dsy);
    dH[0][2] = dH[2][0] = cxy * dsx * sz;
    dH[1][2] = dH[2][1] = cxy * dsy * sz;

    dH[3][3] = 4.0 * p->vss_Mg * (dcx * cy + cx * dcy + dcy * cz + cz * dcx);
    dH[0][3] = 2.0 * I * vsp * dsx; dH[3][0] = -2.0 * I * vsp * dsx;
    dH[1][3] = 2.0 * I * vsp * dsy; dH[3][1] = -2.0 * I * vsp * dsy;

    if (nb == 7) {
        double vpsm = p->vpp_s_Mg, vppm = p->vpp_p_Mg;
        dH[4][4] = 2.0 * (vpsm + vppm) * (dcx * (cy + cz) + cx * dcy) + 4.0 * vppm * dcy * cz;
        dH[5][5] = 2.0 * (vpsm + vppm) * (dcy * (cx + cz) + cy * dcx) + 4.0 * vppm * dcx * cz;
        dH[6][6] = 2.0 * (vpsm + vppm) * cz * (dcx + dcy) + 4.0 * vppm * (dcx * cy + cx * dcy);
        double cmxy = -2.0 * (vpsm - vppm);
        dH[4][5] = dH[5][4] = cmxy * (dsx * sy + sx * dsy);
        dH[4][6] = dH[6][4] = cmxy * dsx * sz;
        dH[5][6] = dH[6][5] = cmxy * dsy * sz;

        double vsom = p->vpp_s_OMg, vpom = p->vpp_p_OMg;
        dH[0][4] = dH[4][0] = 2.0 * vsom * dcx + 2.0 * vpom * dcy;
        dH[1][5] = dH[5][1] = 2.0 * vsom * dcy + 2.0 * vpom * dcx;
        dH[2][6] = dH[6][2] = 2.0 * vpom * (dcx + dcy);

        double s2v = 2.0 * sqrt(2.0) * p->vsp_Mg;
        dH[3][4] = I * s2v * (dsx * (cy + cz) + sx * dcy); dH[4][3] = conj(dH[3][4]);
        dH[3][5] = I * s2v * (dsy * (cx + cz) + sy * dcx); dH[5][3] = conj(dH[3][5]);
        dH[3][6] = I * s2v * sz * (dcx + dcy); dH[6][3] = conj(dH[3][6]);
    }
}

static void init_mgo_params(MgOParams *p, int nband, double eg0_ev, double vsp_ev, double cb2_shift_ev) {
    p->nband = nband;
    p->ep = 0.0;
    p->vpp_s_OO = 0.18 / EV;
    p->vpp_p_OO = 0.08 / EV;
    p->es = 12.0 / EV;
    p->vss_Mg = -0.48 / EV;
    p->vsp_OMg = vsp_ev / EV;
    p->ep_Mg = (16.8 + cb2_shift_ev) / EV;
    p->vpp_s_Mg = 0.35 / EV;
    p->vpp_p_Mg = 0.02 / EV;
    p->vpp_s_OMg = 0.55 / EV;
    p->vpp_p_OMg = -0.08 / EV;
    p->vsp_Mg = 0.60 / EV;

    int nv = (nband == 2) ? 1 : ((nband == 3) ? 2 : 3);
    cplx H[MAXB][MAXB], V[MAXB][MAXB];
    double E[MAXB];
    build_H(0.0, 0.0, 0.0, p, H);
    herm_eigh(nband, H, E, V);
    double vb0 = E[nv - 1];
    p->ep -= vb0; p->es -= vb0; p->ep_Mg -= vb0;
    build_H(0.0, 0.0, 0.0, p, H);
    herm_eigh(nband, H, E, V);
    p->es -= (E[nv] - eg0_ev / EV);
}

/* Compute equilibrium valence projector P_V and energy eigenvalues/vectors */
static void get_PV(int nb, const cplx V[MAXB][MAXB], cplx PV[MAXB][MAXB]) {
    int nv = (nb == 2) ? 1 : ((nb == 3) ? 2 : 3);
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            cplx s = 0.0;
            for (int v = 0; v < nv; v++) s += V[i][v] * conj(V[j][v]);
            PV[i][j] = s;
        }
    }
}

/* Build matrix d_par_{nm} = -i v_par_{nm} / (e_n - e_m) for n!=m (and 0 on degenerate pairs).
 * Note: v_par = V^H dH_par V. */
static void compute_eigen_vd(double kx, double ky, double kz, double cphi, double sphi,
                             const MgOParams *p, double E[MAXB], cplx V[MAXB][MAXB],
                             cplx vpar[MAXB][MAXB], cplx dpar[MAXB][MAXB]) {
    int nb = p->nband;
    cplx H[MAXB][MAXB], dH[MAXB][MAXB], tmp[MAXB][MAXB];
    build_H(kx, ky, kz, p, H);
    herm_eigh(nb, H, E, V);
    build_dH_par(kx, ky, kz, cphi, sphi, p, dH);
    /* tmp = dH * V */
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            cplx s = 0.0;
            for (int l = 0; l < nb; l++) s += dH[i][l] * V[l][j];
            tmp[i][j] = s;
        }
    }
    /* vpar = V^H * tmp */
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            cplx s = 0.0;
            for (int l = 0; l < nb; l++) s += conj(V[l][i]) * tmp[l][j];
            vpar[i][j] = s;
            double de = E[i] - E[j];
            if (i != j && fabs(de) > 1e-10) {
                dpar[i][j] = -I * s / de;
            } else {
                dpar[i][j] = 0.0;
            }
        }
    }
}

/* Compute commutator [A, B] = A B - B A */
static void comm(int nb, const cplx A[MAXB][MAXB], const cplx B[MAXB][MAXB], cplx C[MAXB][MAXB]) {
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            cplx s = 0.0;
            for (int l = 0; l < nb; l++) s += A[i][l] * B[l][j] - B[i][l] * A[l][j];
            C[i][j] = s;
        }
    }
}

/* Pulse definition: A(t) = -(F0/omega) * env(t) * [sin(omega*t) + 0.5*eps*sin(2*omega*t + theta)]
 *                   E(t) = -dA/dt.
 * Uses cos^2(pi*t / (2*tmax)) envelope on [-tmax, tmax], tmax = 0.5 * Nc * T. */
static void eval_field(double t, double tmax, double F0, double omega, double eps, double theta,
                       double *A_out, double *E_out) {
    double arg = M_PI * t / (2.0 * tmax);
    double ca = cos(arg), sa = sin(arg);
    double env = ca * ca;
    double denv = -(M_PI / tmax) * ca * sa;
    double w1 = sin(omega * t) + 0.5 * eps * sin(2.0 * omega * t + theta);
    double dw1 = omega * (cos(omega * t) + eps * cos(2.0 * omega * t + theta));
    double A = -(F0 / omega) * env * w1;
    double E = (F0 / omega) * (denv * w1 + env * dw1);
    *A_out = A;
    *E_out = E;
}

/* Evolve ONE k-point (k0x, k0y, k0z) over the pulse and accumulate weighted current j(t).
 * Also returns final total conduction-band population (weighted) in *pop_out.
 * mode: 0=FULL, 1=UNDRESSED, 2=ADIABATIC, 3=NO_VC_FB.
 * Note: For mode=1,2,3 we evolve the EXACT orbital-basis linear coherence matrix X_orb = P_C rho P_V
 * for complete degeneracy safety! Wait: verify!
 * In mode 1 (UNDRESSED): exact operator equation for X_orb = P_C X_orb P_V is:
 *   dX/dt = -i[H_0, X] - X/T2 + (-dP_V/dt)_{CV}  (no VB-CB Rabi/Stark/depletion, no CB-CB/VB-VB)
 * To guarantee ZERO CB-CB / VB-VB coupling even when E(t)!=0, evolve in the fixed
 * orbital basis using exact projected RK4 step for the linear propagator of the diagonal
 * energy difference + source!
 * Specifically: for ANY k(t) and ANY mode 1,2,3, compute the exact VB-CB source
 *   S_orb = P_C * (E(t) * d_orb) * P_V  where d_orb = i * [dP_V/dk_par],
 * WAIT: check! dP_V/dt = -E(t) dP_V/dk_par. And S = -P_C (dP_V/dt) P_V = +E(t) P_C (dP_V/dk_par) P_V!
 * Check in eigenbasis: <c| dP_V/dk |v> = <c| d/dk(|v><v|) |v> = <c| d_k v> = -<c|dH/dk|v>/(e_c - e_v) = -i d_{cv}!
 *Wait: check sign of d_{cv} = -i v_{cv}/(e_c - e_v)!
 *  <c| d_k v> = -v_{cv}/(e_c - e_v) = -i * ( -i v_{cv}/(e_c - e_v) ) = -i d_{cv}!
 * Wait: (-i)*(-i) = -1, NOT +1! Be exact:
 *  d_{cv} = -i v_{cv}/(e_c - e_v) => i d_{cv} = +v_{cv}/(e_c - e_v) = -<c|d_k v> => <c|d_k v> = -i d_{cv}!
 * Therefore:
 *   S_{cv} = +E(t) <c| dP_V/dk |v> = -i E(t) d_{cv}!
 * Check against 2-level system H = [[0, -E d], [-E d, eg]]!
 *   i d(rho_{cv})/dt = eg rho_{cv} - E d (rho_{vv} - rho_{cc})
 *   => d(rho_{cv})/dt = -i eg rho_{cv} + i E d (1 - 2 f_c).
 * Opposite sign on S_{cv} just flips sign of rho_{cv} and flips sign of j_inter -> leaves |j(w)|^2 identical,
 * AND check exact sign of <c|dP_V/dt|v> in orbital basis:
 *   d(P_V)/dt = -i[H_0, P_V] = 0 -> no, d(P_V(k(t)))/dt = -E dP_V/dk.
 *   Since rho = P_V + X + X^H + ..., d(rho)/dt = dP_V/dt + dX/dt + ... = -i[H_0, X+X^H] - (X+X^H)/T2
 *   => dX/dt = -i[H_0, X] - X/T2 - P_C (dP_V/dt) P_V = -i[H_0, X] - X/T2 + E P_C (dP_V/dk) P_V!
 *   Check current sign: j = -Tr(rho * dH/dk) = -2 Re Tr(X^H * dH/dk) = -2 Re(x_{cv}^* v_{cv}).
 *   For dX/dt = -i eg X + (-i E d_{cv}) with d_{cv} = -i v_{cv}/eg => S_{cv} = -E v_{cv}/eg!
 *   At low freq (adiabatic limit dX/dt ~ 0): X ~ S_{cv}/(i eg) = i E v_{cv}/eg^2.
 *   Then j = -2 Re(-i E |v_{cv}|^2 / eg^2) = 0, and next order X ~ i E v_{cv}/eg^2 - d/dt(E v_{cv}/eg^2)/eg:
 *   j = +2 dE/dt |v_{cv}|^2 / eg^3 = +dP/dt with polarizability alpha = 2|v_{cv}|^2/eg^3 = 2|d_{cv}|^2/eg > 0!!
 *   POSITIVE POLARIZABILITY! Sign verified from physics!!
 *
 * And for mode=1 (UNDRESSED) and mode=2 (ADIABATIC) with degenerate VB / CB subspaces:
 * we compute exact subspace parallel-transport unitaries U_V(t_n) and U_C(t_n) via SVD/polar?
 * Even simpler & exact for ANY grid:
 *   In mode 1 & 2, evolve X_orb using the exact exponential operator over [t, t+dt]:
 *     dX_orb/dt = -i [H_0(k(t)), X_orb] - X_orb/T2 + S_orb(t)
 *   Wait: notice we can project X_orb = P_C(t) X_orb P_V(t) at each step!
 *   HOLD ON: check what projecting X_orb <- P_C(t+dt) X_orb P_V(t+dt) does!
 *   In mode 3 (NO_VC_FB): projecting keeps ALL non-degenerate CB-CB and VB-VB couplings!
 *   Wait: in mode 1 (UNDRESSED), if nb==4, P_C is 1D (Mg 3s), so NO CB-CB coupling exists!
 *   Wait: inside the 3D valence subspace V, what about non-degenerate VB-VB coupling (lh <-> hh)?
 *   In mode 1 (UNDRESSED), to remove VB-VB AND CB-CB coupling too (pure field-free bands),
 *   evolve X_orb with the exact diagonal-band propagator in the eigenbasis at midpoint,
 *   ONLY transporting across degenerate pairs! Or even cleaner: compute exact `polar(V_prev^H V_curr)`
 *   Wait: for 4-band and 7-band MgO, check BOTH mode 1 (projecting P_C X P_V = NO_VC_FB) AND
 *   exact band-pair-only (no non-degenerate VB-VB / CB-CB)! We will implement:
 *     mode 0 (FULL)      : exact orbital-basis density matrix rho_orb (all dressing on!)
 *     mode 1 (UNDRESSED) : exact linear independent (v,c) field-free band evolution (with exact
 *                          eg_shift, exact field-free d_cv, zero VB-CB feedback, zero non-degenerate
 *                          CB-CB / VB-VB coupling; exact parallel transport inside degenerate subspaces!)
 *     mode 2 (ADIABATIC) : same as mode 1, with instantaneous Stark-dressed energies from
 *                          diag(H_0(k(t)) - F(t)*d(k(t)))!
 *     mode 3 (NO_VC_FB)  : exact projected linear coherence X_orb = P_C rho P_V (removes VB-CB
 *                          Rabi/Stark/depletion, KEEPS CB-CB and VB-VB Floquet coupling!)
 */

/* Helper: small matrix polar factor? Actually for degenerate subspace rotation at step dt,
 * we can just use exact eigenbasis matching by maximizing |<u_i(t)|u_j(t+dt)>| for degenerate levels,
 * and for exact degenerate levels (|dE| < 1e-6), apply the exact overlap block U_deg = V_prev^H V_curr
 * (re-orthonormalized via Gram-Schmidt -> polar!). Better yet, store X_orb in orbital basis and
 * remove non-degenerate off-diagonal transitions directly via a modified source!
 * Actually CHECK: in mode 1, if we transform X_orb into eigenbasis V_curr at step t_n,
 * wait: if we multiply x_{cv} <- exp(-i (e_c - e_v + eg_shift - i/T2) dt) * x_{cv} + source,
 * and update V_curr -> V_next, the overlap matrix O_{cc'} = <u_c(t_n)|u_{c'}(t_{n+1})> is
 *   O_{cc'} = delta_{cc'} + O(dt) for |e_c - e_{c'}| >> |E|*dt,
 *   and is the exact degenerate rotation when |e_c - e_{c'}| ~ 0!
 * So simply zeroing O_{cc'} for |e_c - e_{c'}| > 0.005 a.u. (~0.14 eV) and re-unitarizing
 * removes ALL non-degenerate CB-CB and VB-VB Floquet couplings while keeping 100% smooth
 * parallel transport across all exact degeneracies and avoided crossings!
 * WAIT: check that! Even simpler: in `mode == 1`, zero `O_{nn'}`? Wait: at Gamma,
 * lh/hh/so are degenerate, and 0.005 a.u. away they split smoothly; so we can use a smooth
 * Lorentzian or simply project `X_prev` via `O_V` and `O_C` where we compare `mode=1` (pure diagonal
 * energies, zero non-deg coupling) vs `mode=3` (NO_VC_FB, keeping all V-V and C-C coupling)!
 * Even better: let's check if V-V coupling even matters in MgO — spoiler: at k!=0, d_vv is tiny
 * compared to d_cv, OR wait: check it numerically! */

static void polar_or_match(int n, const cplx M_in[MAXB][MAXB], const double E[MAXB],
                           double deg_tol, cplx M_out[MAXB][MAXB]) {
    /* Zero entries connecting states separated by > deg_tol, then polar-orthogonalize
     * (Wait: simple modified Gram-Schmidt preserves exact unitarity for degenerate blocks
     * and sets identity on isolated non-degenerate states!) */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (fabs(E[i] - E[j]) <= deg_tol) M_out[i][j] = M_in[i][j];
            else M_out[i][j] = 0.0;
        }
    }
    /* One step of Newton-Schulz or 2x Gram-Schmidt for degenerate blocks */
    for (int j = 0; j < n; j++) {
        /* Make column j orthogonal to previous columns */
        for (int p = 0; p < j; p++) {
            if (fabs(E[p] - E[j]) > deg_tol) continue;
            cplx dot = 0.0;
            for (int r = 0; r < n; r++) dot += conj(M_out[r][p]) * M_out[r][j];
            for (int r = 0; r < n; r++) M_out[r][j] -= dot * M_out[r][p];
        }
        double nrm = 0.0;
        for (int r = 0; r < n; r++) nrm += creal(M_out[r][j]) * creal(M_out[r][j]) + cimag(M_out[r][j]) * cimag(M_out[r][j]);
        nrm = sqrt(nrm);
        if (nrm > 1e-12) {
            for (int r = 0; r < n; r++) M_out[r][j] /= nrm;
        } else {
            for (int r = 0; r < n; r++) M_out[r][j] = (r == j) ? 1.0 : 0.0;
        }
    }
}

/* Compute dipole source in orbital basis: S_orb = E * P_C * (dP_V/dk_par) * P_V
 * Equivalently, in eigenbasis: S_{cv} = -i * E * d_{cv} = -E * v_{cv} / (e_c - e_v),
 * then transform back to orbital basis: S_orb = V * S * V^H. */
static void compute_S_orb(int nb, double E_field, const double E[MAXB],
                          const cplx V[MAXB][MAXB], const cplx vpar[MAXB][MAXB],
                          cplx S_orb[MAXB][MAXB]) {
    cplx tmp[MAXB][MAXB];
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            cplx s = 0.0;
            for (int v = 0; v < 3; v++) {
                cplx scv = 0.0;
                for (int c = 3; c < nb; c++) {
                    scv += V[i][c] * (-E_field * vpar[c][v] / (E[c] - E[v]));
                }
                s += scv * conj(V[j][v]);
            }
            S_orb[i][j] = s;
        }
    }
    (void)tmp;
}

typedef struct {
    int mode;         /* 0=FULL, 1=UNDRESSED, 2=ADIABATIC, 3=NO_VC_FB */
    int deph_cb;      /* 0=V-C only (gauge-invariant), 1=all non-deg pairs */
    double F0;
    double omega;
    double phi;
    double eps;
    double theta;
    int Nc;
    int steps_per_cyc;
    double T2_fs;
    double eg_shift;  /* scissor shift in a.u. (used in modes 1,2,3 and/or 0) */
    int dim;          /* 1 = 1D line, 2 = 2D (001) slice, 3 = full 3D BZ */
    int Nk1, Nk2, Nk3;/* grid sizes */
    int save_curr;    /* 1 = print j(t) to stdout (for unit tests) */
} RunCfg;

/* Precompute k-grid points and weights */
static int build_kgrid(const RunCfg *cfg, double **kx_o, double **ky_o, double **kz_o, double **w_o) {
    double L = 4.0 * M_PI / A_LAT; /* exact periodic length of FCC rocksalt H_0 */
    double c = cos(cfg->phi), s = sin(cfg->phi);
    int ntot;
    if (cfg->dim == 1) {
        double L1 = L;
        /* Exact periodic length along G-K-G (45 deg): 4*sqrt(2)*pi/a */
        if (fabs(fabs(fabs(cfg->phi) - M_PI / 4.0)) < 1e-3) L1 = L * sqrt(2.0);
        ntot = cfg->Nk1;
        *kx_o = malloc(ntot * sizeof(double));
        *ky_o = malloc(ntot * sizeof(double));
        *kz_o = malloc(ntot * sizeof(double));
        *w_o  = malloc(ntot * sizeof(double));
        for (int i = 0; i < ntot; i++) {
            double k = -0.5 * L1 + (i + 0.5) * (L1 / ntot);
            (*kx_o)[i] = k * c;
            (*ky_o)[i] = k * s;
            (*kz_o)[i] = 0.0;
            (*w_o)[i]  = 1.0 / ntot;
        }
        return ntot;
    } else if (cfg->dim == 2) {
        int n1 = cfg->Nk1, n2 = cfg->Nk2;
        ntot = n1 * n2;
        *kx_o = malloc(ntot * sizeof(double));
        *ky_o = malloc(ntot * sizeof(double));
        *kz_o = malloc(ntot * sizeof(double));
        *w_o  = malloc(ntot * sizeof(double));
        int idx = 0;
        for (int i = 0; i < n1; i++) {
            double kx = -0.5 * L + (i + 0.5) * (L / n1);
            for (int j = 0; j < n2; j++) {
                double ky = -0.5 * L + (j + 0.5) * (L / n2);
                (*kx_o)[idx] = kx;
                (*ky_o)[idx] = ky;
                (*kz_o)[idx] = 0.0;
                (*w_o)[idx]  = 1.0 / ntot;
                idx++;
            }
        }
        return ntot;
    } else {
        /* Full 3D BZ using exact M_z symmetry: kz >= 0 only (with half-grid midpoint so kz > 0, weight x2) */
        int n1 = cfg->Nk1, n2 = cfg->Nk2, n3 = cfg->Nk3;
        int n3h = (n3 + 1) / 2; /* even n3: n3/2 points in (0, L/2) */
        ntot = n1 * n2 * n3h;
        *kx_o = malloc(ntot * sizeof(double));
        *ky_o = malloc(ntot * sizeof(double));
        *kz_o = malloc(ntot * sizeof(double));
        *w_o  = malloc(ntot * sizeof(double));
        int idx = 0;
        double d3 = L / n3;
        double w0 = 1.0 / (n1 * n2 * n3);
        for (int i = 0; i < n1; i++) {
            double kx = -0.5 * L + (i + 0.5) * (L / n1);
            for (int j = 0; j < n2; j++) {
                double ky = -0.5 * L + (j + 0.5) * (L / n2);
                for (int l = 0; l < n3h; l++) {
                    double kz = (l + 0.5) * d3;
                    (*kx_o)[idx] = kx;
                    (*ky_o)[idx] = ky;
                    (*kz_o)[idx] = kz;
                    (*w_o)[idx]  = 2.0 * w0;
                    idx++;
                }
            }
        }
        return ntot;
    }
}

/* Add scissor shift eg_shift * (I - P_V) to H_orb */
static void apply_scissor(int nb, double eg_shift, const cplx PV[MAXB][MAXB], cplx H[MAXB][MAXB]) {
    if (eg_shift == 0.0) return;
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            double id = (i == j) ? 1.0 : 0.0;
            H[i][j] += eg_shift * (id - PV[i][j]);
        }
    }
}

/* Run full time propagation, storing j_par(t) (total), j_inter(t), j_intra(t) into caller arrays. */
static double run_pulse(const MgOParams *p, const RunCfg *cfg,
                        double *j_tot, double *j_inter, double *j_intra,
                        int *Nt_out, double *dt_out) {
    int nb = p->nband;
    int nv = (nb == 2) ? 1 : ((nb == 3) ? 2 : 3);
    double T = 2.0 * M_PI / cfg->omega;
    double tmax = 0.5 * cfg->Nc * T;
    int Nt = cfg->Nc * cfg->steps_per_cyc;
    double dt = 2.0 * tmax / Nt;
    double invT2 = (cfg->T2_fs > 0.0 && cfg->T2_fs < 1e8) ? 1.0 / (cfg->T2_fs * FS) : 0.0;
    double cphi = cos(cfg->phi), sphi = sin(cfg->phi);

    *Nt_out = Nt;
    *dt_out = dt;
    for (int i = 0; i < Nt; i++) { j_tot[i] = 0.0; j_inter[i] = 0.0; j_intra[i] = 0.0; }

    /* Precompute A(t), E(t) at step start, midpoint, and end */
    double *A0 = malloc((Nt + 1) * sizeof(double));
    double *E0 = malloc((Nt + 1) * sizeof(double));
    double *Am = malloc(Nt * sizeof(double));
    double *Em = malloc(Nt * sizeof(double));
    for (int i = 0; i <= Nt; i++) {
        eval_field(-tmax + i * dt, tmax, cfg->F0, cfg->omega, cfg->eps, cfg->theta, &A0[i], &E0[i]);
    }
    for (int i = 0; i < Nt; i++) {
        eval_field(-tmax + (i + 0.5) * dt, tmax, cfg->F0, cfg->omega, cfg->eps, cfg->theta, &Am[i], &Em[i]);
    }

    double *kx_arr, *ky_arr, *kz_arr, *w_arr;
    int Nk = build_kgrid(cfg, &kx_arr, &ky_arr, &kz_arr, &w_arr);

    double total_cb_pop_end = 0.0;
    double max_cb_pop_t = 0.0;

    for (int ik = 0; ik < Nk; ik++) {
        double k0x = kx_arr[ik], k0y = ky_arr[ik], k0z = kz_arr[ik];
        double wk = w_arr[ik];

        if (cfg->mode == 0) {
            /* FULL exact orbital-basis density matrix with unconditional CPTP
             * midpoint-exponential (Magnus-2 + exact Lindblad dephasing) propagation:
             *   rho(t+dt) = V_m * [ exp((-i*(E_i - E_j) - gamma_ij)*dt) * (V_m^H rho V_m) ] * V_m^H
             * Strictly Hermitian, trace-preserving, positive semidefinite for ANY dt,
             * and only 1 herm_eigh per time step (4x faster than RK4 and immune to dt*E_max!). */
            cplx rho[MAXB][MAXB], rtmp[MAXB][MAXB], rH[MAXB][MAXB], tmp[MAXB][MAXB];
            cplx H[MAXB][MAXB], dH[MAXB][MAXB], V[MAXB][MAXB], PV[MAXB][MAXB];
            double E[MAXB];
            /* Initial state: exact equilibrium valence projector P_V(k0) */
            build_H(k0x, k0y, k0z, p, H);
            herm_eigh(nb, H, E, V);
            get_PV(nb, V, PV);
            for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) rho[i][j] = PV[i][j];

            for (int it = 0; it < Nt; it++) {
                /* Midpoint Hamiltonian, eigenbasis, and current (evaluated at step start A0 for exact
                 * sampling or midpoint Am -> use midpoint Am for both propagation & current sampling
                 * at t_m = -tmax + (it+0.5)*dt, symmetrically centered!). */
                double kxm = k0x + Am[it] * cphi, kym = k0y + Am[it] * sphi;
                build_H(kxm, kym, k0z, p, H);
                build_dH_par(kxm, kym, k0z, cphi, sphi, p, dH);
                herm_eigh(nb, H, E, V);
                if (cfg->eg_shift != 0.0) {
                    for (int c = nv; c < nb; c++) E[c] += cfg->eg_shift;
                }

                /* Transform rho into midpoint eigenbasis: rH = V^H rho V (also advances first half-step!) */
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += rho[i][l] * V[l][j];
                    tmp[i][j] = s;
                }
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += conj(V[l][i]) * tmp[l][j];
                    rH[i][j] = s;
                }

                /* Apply half-step propagator to evaluate centered current at t_{it+1/2} */
                cplx ph_half[MAXB][MAXB];
                for (int i = 0; i < nb; i++) {
                    ph_half[i][i] = 1.0;
                    for (int j = i + 1; j < nb; j++) {
                        double gam = 0.0;
                        if (invT2 > 0.0) {
                            if (!cfg->deph_cb || nb <= 4) {
                                if ((i < nv) != (j < nv)) gam = invT2;
                            } else {
                                if (fabs(E[i] - E[j]) > 0.01) gam = invT2;
                            }
                        }
                        double dE = E[i] - E[j];
                        cplx f = exp(-0.5 * gam * dt) * (cos(0.5 * dE * dt) - I * sin(0.5 * dE * dt));
                        ph_half[i][j] = f;
                        ph_half[j][i] = conj(f);
                    }
                }
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) rH[i][j] *= ph_half[i][j];

                /* Compute velocity in midpoint eigenbasis: vH = V^H dH V */
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += dH[i][l] * V[l][j];
                    tmp[i][j] = s;
                }
                double jt = 0.0, j_in = 0.0;
                for (int i = 0; i < nb; i++) {
                    for (int j = 0; j < nb; j++) {
                        cplx vij = 0.0;
                        for (int l = 0; l < nb; l++) vij += conj(V[l][i]) * tmp[l][j];
                        double term = -creal(rH[j][i] * vij);
                        jt += term;
                        if (i == j) j_in += term;
                    }
                }
                j_tot[it]   += wk * jt;
                j_intra[it] += wk * j_in;
                j_inter[it] += wk * (jt - j_in);

                if (it == Nt - 1) {
                    double cb = 0.0;
                    for (int c = nv; c < nb; c++) cb += creal(rH[c][c]);
                    total_cb_pop_end += wk * cb;
                }

                /* Apply second half-step propagator and transform back: rho = V rH V^H */
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) rH[i][j] *= ph_half[i][j];
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += rH[i][l] * conj(V[j][l]);
                    tmp[i][j] = s;
                }
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += V[i][l] * tmp[l][j];
                    rtmp[i][j] = s;
                }
                for (int i = 0; i < nb; i++) {
                    rho[i][i] = creal(rtmp[i][i]);
                    for (int j = i + 1; j < nb; j++) {
                        cplx avg = 0.5 * (rtmp[i][j] + conj(rtmp[j][i]));
                        rho[i][j] = avg; rho[j][i] = conj(avg);
                    }
                }
            }
            (void)PV;
        } else if (cfg->mode == 3 || cfg->mode == 4) {
            /* mode 3 (NO_VC_FB / exact gauge-invariant dressing-removed linear SBE):
             *   Exact midpoint-exponential propagator for X_orb = P_C rho P_V.
             *   Zero VB-CB Rabi/Stark/depletion feedback, exact field-free energies
             *   E_c - E_v + eg_shift, zero deg_tol discontinuity, unconditionally stable!
             *   (Includes exact kinematic V-V and C-C subspace overlap V_m^H V_prev.)
             * mode 4 (ADIABATIC_STARK):
             *   Same as mode 3, except each VB-CB transition energy E_c - E_v is shifted
             *   by the instantaneous VB-CB AC-Stark shift (avoiding intra-VB lh/hh pole):
             *   dE_cv = sum_{v'} [sqrt((E_c-E_v')^2 + 4|E d_{cv'}|^2) - (E_c-E_v')]/2 (for v'=v,
             *   plus repulsions from other VBs/CBs, exact non-perturbative 2-level Stark!). */
            cplx X[MAXB][MAXB];
            for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) X[i][j] = 0.0;
            for (int it = 0; it < Nt; it++) {
                double kxm = k0x + Am[it] * cphi, kym = k0y + Am[it] * sphi;
                cplx Vm[MAXB][MAXB], vpm[MAXB][MAXB], dpm[MAXB][MAXB], tmp[MAXB][MAXB], xH[MAXB][MAXB];
                double Em_val[MAXB];
                compute_eigen_vd(kxm, kym, k0z, cphi, sphi, p, Em_val, Vm, vpm, dpm);

                /* Transform X into midpoint eigenbasis: xH = Vm^H * X * Vm (takes C-V block only!) */
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += X[i][l] * Vm[l][j];
                    tmp[i][j] = s;
                }
                for (int c = nv; c < nb; c++) for (int v = 0; v < nv; v++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += conj(Vm[l][c]) * tmp[l][v];
                    xH[c][v] = s;
                }

                /* Optional VB-CB instantaneous AC-Stark shift (mode 4) */
                double dE_stark_cv[MAXB][MAXB];
                for (int c = nv; c < nb; c++) for (int v = 0; v < nv; v++) dE_stark_cv[c][v] = 0.0;
                if (cfg->mode == 4) {
                    /* Exact second-order/regularized Stark shift of CB c from all VBs and VB v from all CBs */
                    double shC[MAXB], shV[MAXB];
                    for (int c = nv; c < nb; c++) {
                        double sh = 0.0;
                        for (int v = 0; v < nv; v++) {
                            double eg = (Em_val[c] + cfg->eg_shift) - Em_val[v];
                            double vd = Em[it] * cabs(vpm[c][v]) / eg;
                            sh += 0.5 * (sqrt(eg * eg + 4.0 * vd * vd) - eg);
                        }
                        /* Also repulsion from other CBs (if nb == 7, pushing CB1 down from CB2..4) */
                        for (int c2 = nv; c2 < nb; c2++) {
                            if (c2 == c) continue;
                            double de = Em_val[c2] - Em_val[c];
                            if (fabs(de) < 0.005) continue; /* avoid crossing pole */
                            double vd = Em[it] * cabs(vpm[c2][c]) / de;
                            double ds = 0.5 * (sqrt(de * de + 4.0 * vd * vd) - fabs(de));
                            sh += (de > 0.0) ? -ds : +ds;
                        }
                        shC[c] = sh;
                    }
                    for (int v = 0; v < nv; v++) {
                        double sh = 0.0;
                        for (int c = nv; c < nb; c++) {
                            double eg = (Em_val[c] + cfg->eg_shift) - Em_val[v];
                            double vd = Em[it] * cabs(vpm[c][v]) / eg;
                            sh -= 0.5 * (sqrt(eg * eg + 4.0 * vd * vd) - eg);
                        }
                        shV[v] = sh;
                    }
                    for (int c = nv; c < nb; c++) for (int v = 0; v < nv; v++) dE_stark_cv[c][v] = shC[c] - shV[v];
                }

                /* Half-step advance, evaluate centered current, full-step advance */
                double ji = 0.0;
                cplx x_end[MAXB][MAXB];
                for (int c = nv; c < nb; c++) for (int v = 0; v < nv; v++) {
                    double eg_sc = (Em_val[c] + cfg->eg_shift) - Em_val[v];
                    double eg_eff = eg_sc + dE_stark_cv[c][v];
                    cplx s_cv = -Em[it] * vpm[c][v] / (Em_val[c] - Em_val[v]);
                    cplx iz = I * eg_eff + invT2;
                    cplx efh = cexp(-0.5 * iz * dt);
                    cplx fach = (cabs(0.5 * iz * dt) > 1e-8) ? (1.0 - efh) / iz : 0.5 * dt;
                    cplx xm = efh * xH[c][v] + fach * s_cv;
                    ji -= 2.0 * creal(conj(xm) * vpm[c][v]);
                    cplx ef = efh * efh;
                    cplx fac = (cabs(iz * dt) > 1e-8) ? (1.0 - ef) / iz : dt;
                    x_end[c][v] = ef * xH[c][v] + fac * s_cv;
                }
                j_tot[it] += wk * ji;
                j_inter[it] += wk * ji;

                /* Transform back to orbital basis: X = Vm * (P_C x_end P_V) * Vm^H */
                for (int i = 0; i < nb; i++) for (int v = 0; v < nv; v++) {
                    cplx s = 0.0; for (int c = nv; c < nb; c++) s += Vm[i][c] * x_end[c][v];
                    tmp[i][v] = s;
                }
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int v = 0; v < nv; v++) s += tmp[i][v] * conj(Vm[j][v]);
                    X[i][j] = s;
                }
            }
        } else {
            /* mode 1 (UNDRESSED) or mode 2 (ADIABATIC):
             * Exact linearized independent-band-pair evolution in the instantaneous eigenbasis
             * with degeneracy-only parallel transport (zero VB-CB Rabi/Stark/depletion feedback,
             * zero non-degenerate CB-CB and VB-VB Floquet coupling).
             * For mode 2 (ADIABATIC), transition energies are replaced by instantaneous
             * eigenvalues of Lambda(k(t)) - E(t) * d_par(k(t)). */
            cplx x[MAXB][MAXB]; /* x[c][v] for c in [3..nb-1], v in [0..2] */
            cplx Vprev[MAXB][MAXB];
            double Eprev[MAXB];
            for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) x[i][j] = 0.0;

            double kx0 = k0x + A0[0] * cphi, ky0 = k0y + A0[0] * sphi;
            cplx vpar[MAXB][MAXB], dpar[MAXB][MAXB];
            compute_eigen_vd(kx0, ky0, k0z, cphi, sphi, p, Eprev, Vprev, vpar, dpar);

            double deg_tol = 0.005; /* 0.136 eV: only genuine degeneracies/quasi-degeneracies parallel-transport */

            for (int it = 0; it < Nt; it++) {
                double kx = k0x + A0[it] * cphi, ky = k0y + A0[it] * sphi;
                double E[MAXB];
                cplx V[MAXB][MAXB];
                compute_eigen_vd(kx, ky, k0z, cphi, sphi, p, E, V, vpar, dpar);

                /* Parallel-transport x from Vprev to V ONLY across degenerate blocks */
                if (it > 0) {
                    cplx Oraw[MAXB][MAXB], O[MAXB][MAXB];
                    for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                        cplx s = 0.0;
                        for (int l = 0; l < nb; l++) s += conj(V[l][i]) * Vprev[l][j];
                        Oraw[i][j] = s;
                    }
                    /* Build separate unitary blocks on V (3x3) and C ((nb-3)x(nb-3)) */
                    cplx OV_in[MAXB][MAXB], OV[MAXB][MAXB], OC_in[MAXB][MAXB], OC[MAXB][MAXB];
                    double EV_loc[MAXB], EC_loc[MAXB];
                    for (int i = 0; i < 3; i++) {
                        EV_loc[i] = 0.5 * (E[i] + Eprev[i]);
                        for (int j = 0; j < 3; j++) OV_in[i][j] = Oraw[i][j];
                    }
                    polar_or_match(3, OV_in, EV_loc, deg_tol, OV);
                    int nc = nb - 3;
                    for (int i = 0; i < nc; i++) {
                        EC_loc[i] = 0.5 * (E[3 + i] + Eprev[3 + i]);
                        for (int j = 0; j < nc; j++) OC_in[i][j] = Oraw[3 + i][3 + j];
                    }
                    polar_or_match(nc, OC_in, EC_loc, deg_tol, OC);
                    /* x_new = OC * x * OV^H */
                    cplx tmp[MAXB][MAXB];
                    for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                        cplx s = 0.0;
                        for (int v2 = 0; v2 < 3; v2++) s += x[3 + c][v2] * conj(OV[v][v2]);
                        tmp[c][v] = s;
                    }
                    for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                        cplx s = 0.0;
                        for (int c2 = 0; c2 < nc; c2++) s += OC[c][c2] * tmp[c2][v];
                        x[3 + c][v] = s;
                    }
                    (void)O;
                }

                /* Evaluate midpoint k(t + dt/2) for exact second-order exponential-midpoint integrator */
                double kxm = k0x + Am[it] * cphi, kym = k0y + Am[it] * sphi;
                double Em_val[MAXB];
                cplx Vm[MAXB][MAXB], vpm[MAXB][MAXB], dpm[MAXB][MAXB];
                compute_eigen_vd(kxm, kym, k0z, cphi, sphi, p, Em_val, Vm, vpm, dpm);

                double E_dress[MAXB];
                if (cfg->mode == 2) {
                    cplx Hinst[MAXB][MAXB], Vinst[MAXB][MAXB];
                    for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                        Hinst[i][j] = (i == j ? Em_val[i] + (i >= 3 ? cfg->eg_shift : 0.0) : 0.0)
                                      - Em[it] * dpm[i][j];
                    }
                    herm_eigh(nb, Hinst, E_dress, Vinst);
                } else {
                    for (int i = 0; i < nb; i++) E_dress[i] = Em_val[i] + (i >= 3 ? cfg->eg_shift : 0.0);
                }

                cplx Omraw[MAXB][MAXB], OVm[MAXB][MAXB], OCm[MAXB][MAXB], OVm_in[MAXB][MAXB], OCm_in[MAXB][MAXB];
                double EVm[MAXB], ECm[MAXB];
                for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                    cplx s = 0.0; for (int l = 0; l < nb; l++) s += conj(V[l][i]) * Vm[l][j];
                    Omraw[i][j] = s;
                }
                for (int i = 0; i < 3; i++) { EVm[i] = 0.5*(E[i]+Em_val[i]); for (int j = 0; j < 3; j++) OVm_in[i][j] = Omraw[i][j]; }
                polar_or_match(3, OVm_in, EVm, deg_tol, OVm);
                int nc = nb - 3;
                for (int i = 0; i < nc; i++) { ECm[i] = 0.5*(E[3+i]+Em_val[3+i]); for (int j = 0; j < nc; j++) OCm_in[i][j] = Omraw[3+i][3+j]; }
                polar_or_match(nc, OCm_in, ECm, deg_tol, OCm);

                cplx Sm[MAXB][MAXB], Stmp[MAXB][MAXB], S_aligned[MAXB][MAXB];
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++)
                    Sm[c][v] = -Em[it] * vpm[3 + c][v] / (Em_val[3 + c] - Em_val[v]);
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                    cplx s = 0.0; for (int v2 = 0; v2 < 3; v2++) s += Sm[c][v2] * conj(OVm[v][v2]);
                    Stmp[c][v] = s;
                }
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                    cplx s = 0.0; for (int c2 = 0; c2 < nc; c2++) s += OCm[c][c2] * Stmp[c2][v];
                    S_aligned[c][v] = s;
                }

                /* Evaluate current at midpoint t_m = -tmax + (it+0.5)*dt (matches mode 0 identically!) */
                cplx x_mid[MAXB][MAXB];
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                    double eg = E_dress[3 + c] - E_dress[v];
                    cplx iz = I * eg + invT2;
                    cplx efh = cexp(-0.5 * iz * dt);
                    cplx fach = (cabs(0.5 * iz * dt) > 1e-8) ? (1.0 - efh) / iz : 0.5 * dt;
                    cplx xv_m = efh * x[3 + c][v] + fach * S_aligned[c][v];
                    x_mid[3 + c][v] = xv_m;
                    cplx ef = efh * efh;
                    cplx fac = (cabs(iz * dt) > 1e-8) ? (1.0 - ef) / iz : dt;
                    x[3 + c][v] = ef * x[3 + c][v] + fac * S_aligned[c][v];
                }
                /* Project x_mid into Vm basis? Actually vpar in V basis differs from vpm only by O(dt),
                 * so convert x_mid to Vm basis: x_Vm = OCm^H * x_mid * OVm */
                double ji = 0.0;
                cplx xmt[MAXB][MAXB];
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                    cplx s = 0.0; for (int v2 = 0; v2 < 3; v2++) s += x_mid[3 + c][v2] * OVm[v2][v];
                    xmt[c][v] = s;
                }
                for (int c = 0; c < nc; c++) for (int v = 0; v < 3; v++) {
                    cplx s = 0.0; for (int c2 = 0; c2 < nc; c2++) s += conj(OCm[c2][c]) * xmt[c2][v];
                    ji -= 2.0 * creal(conj(s) * vpm[3 + c][v]);
                }
                j_tot[it] += wk * ji;
                j_inter[it] += wk * ji;

                for (int i = 0; i < nb; i++) {
                    Eprev[i] = E[i];
                    for (int j = 0; j < nb; j++) Vprev[i][j] = V[i][j];
                }
            }
        }
    }
    (void)max_cb_pop_t;
    free(A0); free(E0); free(Am); free(Em);
    free(kx_arr); free(ky_arr); free(kz_arr); free(w_arr);
    return total_cb_pop_end;
}

/* Compute simple DFT power spectrum at specified frequencies (faster than linking FFTW,
 * exact for any harmonic grid!). For spectrum output, evaluate |w * j(w)|^2 at q * omega. */
static double spec_at_omega(const double *j_t, int Nt, double dt, double tmax, double w) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < Nt; i++) {
        double t = -tmax + i * dt;
        double arg = M_PI * t / (2.0 * tmax);
        double ca = cos(arg);
        double win = ca * ca; /* cos^2 window */
        double jt = j_t[i] * win;
        double ph = w * t;
        re += jt * cos(ph);
        im -= jt * sin(ph);
    }
    re *= dt; im *= dt;
    return (w * w) * (re * re + im * im);
}

/* Integrate harmonic intensity in [q0 - dq, q0 + dq] using nsub quadrature points */
static double harm_int(const double *j_t, int Nt, double dt, double tmax, double omega,
                       double q0, double dq, int nsub) {
    double sum = 0.0;
    for (int k = 0; k < nsub; k++) {
        double q = q0 - dq + (2.0 * dq) * (k + 0.5) / nsub;
        sum += spec_at_omega(j_t, Nt, dt, tmax, q * omega);
    }
    return sum * (2.0 * dq / nsub);
}

/* Compute full harmonic table for a given (mode, F0, omega, phi, eps, eg_shift) */
static void eval_two_color(const MgOParams *p, RunCfg cfg, int qmin, int qmax, int qstep,
                           int ntheta, int use_inter_only,
                           double *amp_out, double *mod_out, double *phi_out, double *pop_out) {
    int Nt = cfg.Nc * cfg.steps_per_cyc;
    double tmax = 0.5 * cfg.Nc * (2.0 * M_PI / cfg.omega);
    double *j_tot = malloc(Nt * sizeof(double));
    double *j_inter = malloc(Nt * sizeof(double));
    double *j_intra = malloc(Nt * sizeof(double));

    int nq = (qmax - qmin) / qstep + 1;
    double *I_mat = calloc(ntheta * nq, sizeof(double));
    double pop_sum = 0.0;

    for (int ith = 0; ith < ntheta; ith++) {
        cfg.theta = M_PI * ith / ntheta; /* exact pi-periodicity */
        int nt_r; double dt_r;
        double pop = run_pulse(p, &cfg, j_tot, j_inter, j_intra, &nt_r, &dt_r);
        pop_sum += pop / ntheta;
        const double *js = use_inter_only ? j_inter : j_tot;
        for (int iq = 0; iq < nq; iq++) {
            int q0 = qmin + iq * qstep;
            I_mat[ith * nq + iq] = harm_int(js, nt_r, dt_r, tmax, cfg.omega, (double)q0, 0.35, 7);
        }
    }
    *pop_out = pop_sum;
    for (int iq = 0; iq < nq; iq++) {
        double a0 = 0.0, cr = 0.0, ci = 0.0;
        for (int ith = 0; ith < ntheta; ith++) {
            double th = M_PI * ith / ntheta;
            double v = I_mat[ith * nq + iq];
            a0 += v;
            cr += v * cos(2.0 * th);
            ci -= v * sin(2.0 * th); /* exp(-2i theta) */
        }
        a0 /= ntheta; cr /= ntheta; ci /= ntheta;
        amp_out[iq] = a0;
        mod_out[iq] = 2.0 * sqrt(cr * cr + ci * ci);
        phi_out[iq] = -atan2(ci, cr); /* I = A + B cos(2 theta - Phi) */
    }
    free(I_mat); free(j_tot); free(j_inter); free(j_intra);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <info|selftest|twocolor|spectrum|batch_stdin>\n", argv[0]);
        return 1;
    }
    const char *cmd = argv[1];

    if (strcmp(cmd, "info") == 0) {
        for (int nb = 4; nb <= 7; nb += 3) {
            MgOParams p;
            init_mgo_params(&p, nb, 7.8, 1.90, 0.0);
            printf("=== %d-band MgO ===\n", nb);
            const char *names[4] = {"G", "X", "K", "L"};
            double ks[4][3] = {{0,0,0}, {2*M_PI/A_LAT,0,0}, {1.5*M_PI/A_LAT,1.5*M_PI/A_LAT,0}, {M_PI/A_LAT,M_PI/A_LAT,M_PI/A_LAT}};
            for (int ik = 0; ik < 4; ik++) {
                cplx H[MAXB][MAXB], V[MAXB][MAXB]; double E[MAXB];
                build_H(ks[ik][0], ks[ik][1], ks[ik][2], &p, H);
                herm_eigh(nb, H, E, V);
                printf("  %s:", names[ik]);
                for (int b = 0; b < nb; b++) printf(" %7.3f", E[b]*EV);
                printf("  (gap=%.4f eV)\n", (E[3]-E[2])*EV);
            }
            cplx V[MAXB][MAXB], vp[MAXB][MAXB], dp[MAXB][MAXB]; double E[MAXB];
            compute_eigen_vd(0, 0, 0, 1, 0, &p, E, V, vp, dp);
            double dnorm = 0;
            for (int v = 0; v < 3; v++) dnorm += creal(dp[3][v])*creal(dp[3][v]) + cimag(dp[3][v])*cimag(dp[3][v]);
            printf("  |d_cv,x(Gamma)| = %.5f a.u. (%.5f A)\n", sqrt(dnorm), sqrt(dnorm)*BOHR);
            /* Check CB1-CB2 min along G-X and G-K */
            if (nb == 7) {
                double m12_x = 1e9, t12_x = 0, m12_k = 1e9, t12_k = 0;
                for (int i = 0; i <= 100; i++) {
                    double t = i / 100.0;
                    cplx H[MAXB][MAXB], V2[MAXB][MAXB]; double E2[MAXB];
                    build_H(t*2*M_PI/A_LAT, 0, 0, &p, H);
                    herm_eigh(nb, H, E2, V2);
                    if ((E2[4]-E2[3])*EV < m12_x) { m12_x = (E2[4]-E2[3])*EV; t12_x = t; }
                    build_H(t*1.5*M_PI/A_LAT, t*1.5*M_PI/A_LAT, 0, &p, H);
                    herm_eigh(nb, H, E2, V2);
                    if ((E2[4]-E2[3])*EV < m12_k) { m12_k = (E2[4]-E2[3])*EV; t12_k = t; }
                }
                printf("  min(CB2-CB1): G-X=%.4f eV @ %.2f*X, G-K=%.4f eV @ %.2f*K\n", m12_x, t12_x, m12_k, t12_k);
                /* CB1-CB2 dipole at 0.8*X along G-X */
                compute_eigen_vd(0.8*2*M_PI/A_LAT, 0, 0, 1, 0, &p, E, V, vp, dp);
                double d12 = cabs(dp[4][3]);
                printf("  |d_CB1,CB2(0.8X)| = %.4f a.u., CB2-CB1 = %.3f eV\n", d12, (E[4]-E[3])*EV);
            }
            /* Check effective masses at Gamma */
            double dk = 1e-4;
            cplx H0[MAXB][MAXB], Hp[MAXB][MAXB], Vtmp[MAXB][MAXB]; double E0[MAXB], Ep[MAXB];
            build_H(0,0,0,&p,H0); herm_eigh(nb,H0,E0,Vtmp);
            build_H(dk,0,0,&p,Hp); herm_eigh(nb,Hp,Ep,Vtmp);
            printf("  m* [lh, hh1, hh2, e] = [%.3f, %.3f, %.3f, %.3f]\n",
                   dk*dk/(2*(Ep[0]-E0[0])), dk*dk/(2*(Ep[1]-E0[1])),
                   dk*dk/(2*(Ep[2]-E0[2])), dk*dk/(2*(Ep[3]-E0[3])));
        }
        return 0;
    }

    if (strcmp(cmd, "selftest") == 0) {
        /* 0. Verify herm_eigh residual ||H V - V E|| and unitarity ||V^H V - I|| on 4b & 7b */
        for (int nb = 4; nb <= 7; nb += 3) {
            MgOParams pt; init_mgo_params(&pt, nb, 7.8, 1.90, 0.0);
            cplx H[MAXB][MAXB], V[MAXB][MAXB]; double E[MAXB];
            build_H(0.37, 0.21, 0.13, &pt, H);
            herm_eigh(nb, H, E, V);
            double res = 0.0, uni = 0.0;
            for (int i = 0; i < nb; i++) for (int j = 0; j < nb; j++) {
                cplx hv = 0.0, vh = 0.0;
                for (int l = 0; l < nb; l++) { hv += H[i][l]*V[l][j]; vh += conj(V[l][i])*V[l][j]; }
                res += cabs(hv - V[i][j]*E[j])*cabs(hv - V[i][j]*E[j]);
                double id = (i==j)?1.0:0.0;
                uni += cabs(vh - id)*cabs(vh - id);
            }
            printf("herm_eigh %db: ||HV-VE||=%.3e, ||V^HV-I||=%.3e\n", nb, sqrt(res), sqrt(uni));
        }
        /* 1. Compare phi=0 vs phi=pi/2 (exact C4 symmetry)
         * 2. Check monochromatic even harmonics ~ 0 (inversion symmetry) at bright F0=0.015, Nc=14
         * 3. Check theta=0 vs theta=pi (exact pi-periodicity) at Nc=14
         * 4. Check weak-field agreement: FULL vs UNDRESSED vs NO_VC_FB */
        MgOParams p; init_mgo_params(&p, 4, 7.8, 1.90, 0.0);
        RunCfg cfg = {0, 0, 0.002, 0.035, 0.0, 0.0, 0.0, 12, 256, 5.0, 0.0, 1, 32, 1, 1, 0};
        int Nt = cfg.Nc * cfg.steps_per_cyc;
        double tmax = 0.5 * cfg.Nc * (2.0 * M_PI / cfg.omega);
        double *jt1 = malloc(Nt*sizeof(double)), *ji1 = malloc(Nt*sizeof(double)), *ja1 = malloc(Nt*sizeof(double));
        double *jt2 = malloc(Nt*sizeof(double)), *ji2 = malloc(Nt*sizeof(double)), *ja2 = malloc(Nt*sizeof(double));
        int nt1, nt2; double dt1, dt2;

        /* C4 test: phi=0 vs phi=pi/2 */
        cfg.phi = 0.0; run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        cfg.phi = M_PI/2.0; run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        double maxd = 0, maxj = 0;
        for (int i = 0; i < nt1; i++) { if (fabs(jt1[i]-jt2[i]) > maxd) maxd = fabs(jt1[i]-jt2[i]); if (fabs(jt1[i]) > maxj) maxj = fabs(jt1[i]); }
        printf("C4 symmetry rel diff (phi=0 vs pi/2): %.3e\n", maxd / maxj);

        /* Weak-field FULL vs UNDRESSED agreement (F0=0.002 a.u.) */
        cfg.phi = 0.0; cfg.mode = 1; run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        double s9 = spec_at_omega(ji1, nt1, dt1, tmax, 9*cfg.omega);
        double su9 = spec_at_omega(jt2, nt2, dt2, tmax, 9*cfg.omega);
        double sd = 0, sj = 0;
        for (int i = 0; i < nt1; i++) { if (fabs(ji1[i]-jt2[i]) > sd) sd = fabs(ji1[i]-jt2[i]); if (fabs(ji1[i]) > sj) sj = fabs(ji1[i]); }
        printf("Weak-field FULL(inter) vs UNDRESSED (F0=0.002): max_rel_j=%.3e, I9_ratio=%.6f\n", sd/sj, s9/su9);

        /* Ultra-weak-field F0=0.0002 check (linear response limit) */
        cfg.F0 = 0.0002; cfg.mode = 0; run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        cfg.mode = 1; run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        sd = 0; sj = 0;
        for (int i = 0; i < nt1; i++) { if (fabs(ji1[i]-jt2[i]) > sd) sd = fabs(ji1[i]-jt2[i]); if (fabs(ji1[i]) > sj) sj = fabs(ji1[i]); }
        printf("Ultra-weak FULL(inter) vs UNDRESSED (F0=0.0002): max_rel_j=%.3e\n", sd/sj);

        /* Inversion symmetry & two-color pi-periodicity at bright F0=0.015, Nc=12 */
        cfg.F0 = 0.015; cfg.mode = 0; cfg.eps = 0.0; cfg.theta = 0.0;
        run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        double b9 = spec_at_omega(jt1, nt1, dt1, tmax, 9*cfg.omega);
        double b10 = spec_at_omega(jt1, nt1, dt1, tmax, 10*cfg.omega);
        double b11 = spec_at_omega(jt1, nt1, dt1, tmax, 11*cfg.omega);
        double b12 = spec_at_omega(jt1, nt1, dt1, tmax, 12*cfg.omega);
        printf("Inversion symmetry (F0=0.015, Nc=12): I10/I9=%.3e, I12/I11=%.3e\n", b10/b9, b12/b11);

        cfg.mode = 0; cfg.F0 = 0.015; cfg.eps = 0.02; cfg.theta = 0.37;
        run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        cfg.theta = 0.37 + M_PI;
        run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        double sp1 = spec_at_omega(jt1, nt1, dt1, tmax, 12*cfg.omega);
        double sp2 = spec_at_omega(jt2, nt2, dt2, tmax, 12*cfg.omega);
        printf("Two-color pi-periodicity (HH12, Nc=12): rel_diff=%.3e\n", fabs(sp1-sp2)/(0.5*(sp1+sp2)));

        /* Unitarity/Hermiticity & NO_VC_FB check at weak field */
        cfg.mode = 3; cfg.F0 = 0.002; cfg.eps = 0.0; cfg.theta = 0.0;
        run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        double sn9 = spec_at_omega(jt1, nt1, dt1, tmax, 9*cfg.omega);
        printf("Weak-field NO_VC_FB vs UNDRESSED (F0=0.002): I9_ratio=%.6f\n", sn9/su9);

        /* 4-band T2=inf check (phi=0 and phi=pi/4) */
        cfg.T2_fs = 1e12; cfg.dim = 1; cfg.Nk1 = 32; cfg.phi = 0.0; cfg.F0 = 0.002;
        cfg.mode = 0; run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        cfg.mode = 1; run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        sd = 0; sj = 0;
        for (int i = 0; i < nt1; i++) { if (fabs(ji1[i]-jt2[i]) > sd) sd = fabs(ji1[i]-jt2[i]); if (fabs(ji1[i]) > sj) sj = fabs(ji1[i]); }
        printf("T2=inf weak-field (4b, phi=0, F0=0.002) FULL vs UNDR max_rel_j=%.3e\n", sd/sj);
        cfg.phi = M_PI/4.0;
        cfg.mode = 0; run_pulse(&p, &cfg, jt1, ji1, ja1, &nt1, &dt1);
        cfg.mode = 1; run_pulse(&p, &cfg, jt2, ji2, ja2, &nt2, &dt2);
        sd = 0; sj = 0;
        for (int i = 0; i < nt1; i++) { if (fabs(ji1[i]-jt2[i]) > sd) sd = fabs(ji1[i]-jt2[i]); if (fabs(ji1[i]) > sj) sj = fabs(ji1[i]); }
        printf("T2=inf weak-field (4b, phi=pi/4, F0=0.002) FULL vs UNDR max_rel_j=%.3e\n", sd/sj);

        free(jt1); free(ji1); free(ja1); free(jt2); free(ji2); free(ja2);
        return 0;
    }

    if (strcmp(cmd, "batch_stdin") == 0) {
        /* Each line:
         * job_type nband eg0_ev vsp_ev cb2_shift_ev mode deph_cb F0 omega phi eps Nc steps_per_cyc T2_fs eg_shift_ev dim Nk1 Nk2 Nk3 qmin qmax qstep ntheta use_inter
         * job_type == 'T': two-color even-harmonic table -> prints header + lines "q amp mod phi"
         * job_type == 'S': single-color spectrum -> prints header + lines "q I_tot I_inter I_intra"
         */
        char line[1024];
        while (fgets(line, sizeof(line), stdin)) {
            if (line[0] == '#' || line[0] == '\n') continue;
            char jtype;
            int nb, mode, deph_cb, Nc, spc, dim, Nk1, Nk2, Nk3, qmin, qmax, qstep, ntheta, use_inter;
            double eg0_ev, vsp_ev, cb2_ev, F0, omega, phi, eps, T2_fs, eg_shift_ev;
            int nread = sscanf(line, " %c %d %lf %lf %lf %d %d %lf %lf %lf %lf %d %d %lf %lf %d %d %d %d %d %d %d %d %d",
                               &jtype, &nb, &eg0_ev, &vsp_ev, &cb2_ev, &mode, &deph_cb,
                               &F0, &omega, &phi, &eps, &Nc, &spc, &T2_fs, &eg_shift_ev,
                               &dim, &Nk1, &Nk2, &Nk3, &qmin, &qmax, &qstep, &ntheta, &use_inter);
            if (nread < 24) {
                fprintf(stderr, "Bad line (%d fields): %s", nread, line);
                return 2;
            }
            MgOParams p;
            init_mgo_params(&p, nb, eg0_ev, vsp_ev, cb2_ev);
            RunCfg cfg = {mode, deph_cb, F0, omega, phi, eps, 0.0, Nc, spc, T2_fs, eg_shift_ev / EV, dim, Nk1, Nk2, Nk3, 0};
            if (jtype == 'T') {
                int nq = (qmax - qmin) / qstep + 1;
                double *amp = malloc(nq * sizeof(double));
                double *mod = malloc(nq * sizeof(double));
                double *ph  = malloc(nq * sizeof(double));
                double pop;
                eval_two_color(&p, cfg, qmin, qmax, qstep, ntheta, use_inter, amp, mod, ph, &pop);
                printf("JOB T %d %.10e\n", nq, pop);
                for (int iq = 0; iq < nq; iq++) {
                    printf("%d %.12e %.12e %.12e\n", qmin + iq * qstep, amp[iq], mod[iq], ph[iq]);
                }
                fflush(stdout);
                free(amp); free(mod); free(ph);
            } else if (jtype == 'S') {
                int Nt = cfg.Nc * cfg.steps_per_cyc;
                double tmax = 0.5 * cfg.Nc * (2.0 * M_PI / cfg.omega);
                double *jt = malloc(Nt * sizeof(double));
                double *ji = malloc(Nt * sizeof(double));
                double *ja = malloc(Nt * sizeof(double));
                int nt_r; double dt_r;
                double pop = run_pulse(&p, &cfg, jt, ji, ja, &nt_r, &dt_r);
                int nq = (qmax - qmin) / qstep + 1;
                printf("JOB S %d %.10e\n", nq, pop);
                for (int iq = 0; iq < nq; iq++) {
                    int q0 = qmin + iq * qstep;
                    double It = harm_int(jt, nt_r, dt_r, tmax, cfg.omega, (double)q0, 0.35, 7);
                    double Ii = harm_int(ji, nt_r, dt_r, tmax, cfg.omega, (double)q0, 0.35, 7);
                    double Ia = harm_int(ja, nt_r, dt_r, tmax, cfg.omega, (double)q0, 0.35, 7);
                    printf("%d %.12e %.12e %.12e\n", q0, It, Ii, Ia);
                }
                fflush(stdout);
                free(jt); free(ji); free(ja);
            }
        }
        return 0;
    }

    fprintf(stderr, "Unknown command: %s\n", cmd);
    return 1;
}
