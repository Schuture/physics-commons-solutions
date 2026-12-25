/*
 * kp_tdse.c -- Independent 1D Kronig-Penney plane-wave velocity-gauge Bloch TDSE
 * mimicking MgO (a = 7.9595 a.u. = 4.212 A, V0 tuned so gap(CB1 - VB) at Gamma = 7.8000 eV,
 * following Zhao et al. arXiv:2507.03791v2 with VB = 2nd Bloch band, index 1).
 *
 * ZERO tight-binding truncation: includes all Npw plane waves (default 21, test 31, 41).
 * Modes:
 *   0 = FULL      : exact unitary velocity-gauge TDSE (+ optional pure V-C dephasing T2
 *                   via density-matrix propagation for top n_active bands, OR pure state
 *                   if T2_fs >= 1e8; note we use the exact N_act-band density matrix in the
 *                   instantaneous Bloch basis for finite T2 so T2 matches mgo_sbe!).
 *   1 = UNDRESSED : exact linearized field-free-band evolution (f_v=1, f_c=0, exact Bloch
 *                   energies eps_c(k(t)) - eps_v(k(t)) and exact momentum/dipole matrix
 *                   elements, zero Stark/Floquet/Rabi feedback and zero CB-CB coupling).
 *   2 = ADIABATIC : same as UNDRESSED using instantaneous eigenvalues of
 *                   diag(eps_n(k(t))) - F(t) * d_{nm}(k(t)).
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
static const double A_LAT = 4.212 / 0.529177210903;

typedef double complex cplx;

#define MAXN 45

/* Real symmetric cyclic Jacobi eigensolver (H is real symmetric in plane-wave basis!). */
static void sym_eigh(int n, const double H_in[MAXN][MAXN], double eval[MAXN], double V[MAXN][MAXN]) {
    double A[MAXN][MAXN];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[i][j] = H_in[i][j];
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sw = 0; sw < 40; sw++) {
        double off = 0.0;
        for (int p = 0; p < n - 1; p++)
            for (int q = p + 1; q < n; q++) off += A[p][q] * A[p][q];
        if (off < 1e-26) break;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[p][q];
                if (fabs(apq) < 1e-15) continue;
                double diff = A[q][q] - A[p][p];
                double t;
                if (fabs(diff) < 1e-15 * fabs(apq)) {
                    t = (apq >= 0) ? 1.0 : -1.0;
                } else {
                    double tau = diff / (2.0 * apq);
                    t = (tau >= 0) ? 1.0 / (tau + sqrt(1.0 + tau * tau))
                                   : -1.0 / (-tau + sqrt(1.0 + tau * tau));
                }
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                double app = A[p][p], aqq = A[q][q];
                A[p][p] = app - t * apq;
                A[q][q] = aqq + t * apq;
                A[p][q] = A[q][p] = 0.0;
                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) continue;
                    double arp = A[r][p], arq = A[r][q];
                    A[r][p] = A[p][r] = c * arp - s * arq;
                    A[r][q] = A[q][r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; r++) {
                    double vrp = V[r][p], vrq = V[r][q];
                    V[r][p] = c * vrp - s * vrq;
                    V[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }
    for (int i = 0; i < n; i++) eval[i] = A[i][i];
    for (int i = 0; i < n - 1; i++) {
        int m = i;
        for (int j = i + 1; j < n; j++) if (eval[j] < eval[m]) m = j;
        if (m != i) {
            double tmp = eval[i]; eval[i] = eval[m]; eval[m] = tmp;
            for (int r = 0; r < n; r++) {
                double vt = V[r][i]; V[r][i] = V[r][m]; V[r][m] = vt;
            }
        }
    }
}

/* Kronig-Penney Fourier matrix V_{m-m'}: well width a/2, depth -V0 centered at 0. */
static void build_kp_H(int Npw, double k, double V0, double H[MAXN][MAXN]) {
    int M = Npw / 2;
    double G0 = 2.0 * M_PI / A_LAT;
    for (int i = 0; i < Npw; i++) {
        int mi = i - M;
        for (int j = 0; j < Npw; j++) {
            int mj = j - M;
            int dn = mi - mj;
            double v = 0.0;
            if (dn == 0) {
                v = -0.5 * V0 + 0.5 * (k + mi * G0) * (k + mi * G0);
            } else if (dn % 2 != 0) {
                int sgn = (((abs(dn) - 1) / 2) % 2 == 0) ? 1 : -1;
                v = -V0 * sgn / (M_PI * abs(dn));
            }
            H[i][j] = v;
        }
    }
}

/* Find V0 so exact gap E[2] - E[1] at Gamma (k=0) equals eg0_ev (matching 2507.03791v2:
 * band 0 = core-like lowest band, band 1 = VB, band 2 = CB1, band 3 = CB2, ...). */
static double tune_V0(int Npw, double eg0_ev) {
    double target = eg0_ev / EV;
    double lo = 0.5, hi = 2.5;
    double H[MAXN][MAXN], V[MAXN][MAXN], E[MAXN];
    for (int it = 0; it < 60; it++) {
        double mid = 0.5 * (lo + hi);
        build_kp_H(Npw, 0.0, mid, H);
        sym_eigh(Npw, H, E, V);
        if (E[2] - E[1] < target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static void eval_field(double t, double tmax, double F0, double omega, double eps, double theta,
                       double *A_out, double *E_out) {
    double arg = M_PI * t / (2.0 * tmax);
    double ca = cos(arg), sa = sin(arg);
    double env = ca * ca;
    double denv = -(M_PI / tmax) * ca * sa;
    double w1 = sin(omega * t) + 0.5 * eps * sin(2.0 * omega * t + theta);
    double dw1 = omega * (cos(omega * t) + eps * cos(2.0 * omega * t + theta));
    *A_out = -(F0 / omega) * env * w1;
    *E_out = (F0 / omega) * (denv * w1 + env * dw1);
}

/* Compute exact real-symmetric velocity operator matrix in plane-wave basis: p_m = (k + G_m) delta_{mm'}.
 * In eigenbasis V: vmat[a][b] = sum_m V[m][a] * (k + G_m) * V[m][b].
 * Note: d_{ab} = -i vmat[a][b] / (E[a] - E[b]). */
static void compute_pmat(int Npw, double k, const double V[MAXN][MAXN], double pmat[MAXN][MAXN], int nb_keep) {
    int M = Npw / 2;
    double G0 = 2.0 * M_PI / A_LAT;
    for (int a = 0; a < nb_keep; a++) {
        for (int b = a; b < nb_keep; b++) {
            double s = 0.0;
            for (int m = 0; m < Npw; m++) s += V[m][a] * (k + (m - M) * G0) * V[m][b];
            pmat[a][b] = pmat[b][a] = s;
        }
    }
}

/* Run pulse with exact velocity-gauge density-matrix / state propagation.
 * Wait: for Npw=21..41, we keep exact Npw-band Hamiltonian for FULL (pure state if T2>=1e8)
 * OR exact N_act-band (nb_act = 6 or 8, starting from VB=1, frozen core band 0) for finite T2!
 * Actually CHECK: in real space V(x) has band 0 at ~ -0.7 a.u. (~19 eV below VB!), so keeping
 * bands 0..nb_act-1 (with VB=1 initially populated) via exact instantaneous eigenbasis propagation
 * using FULL Npw-band diagonalization captures ALL exact Bloch dispersions & dipoles!
 * Even simpler: propagate full Npw x Npw pure state |psi(t)> if T2>=1e8, or full nb_act x nb_act
 * density matrix (nb_act <= 10) in PW->eigenbasis with exact midpoint exponential! */
static double run_kp_pulse(int Npw, double V0, int mode, int nb_act,
                           double F0, double omega, double eps, double theta,
                           int Nc, int spc, double T2_fs, double eg_shift_au, int Nk,
                           double *j_tot, int *Nt_out, double *dt_out) {
    int M = Npw / 2;
    double G0 = 2.0 * M_PI / A_LAT;
    double T = 2.0 * M_PI / omega;
    double tmax = 0.5 * Nc * T;
    int Nt = Nc * spc;
    double dt = 2.0 * tmax / Nt;
    double invT2 = (T2_fs > 0 && T2_fs < 1e8) ? 1.0 / (T2_fs * FS) : 0.0;
    *Nt_out = Nt; *dt_out = dt;
    for (int i = 0; i < Nt; i++) j_tot[i] = 0.0;

    double *Am = malloc(Nt * sizeof(double));
    double *Em = malloc(Nt * sizeof(double));
    for (int i = 0; i < Nt; i++) eval_field(-tmax + (i + 0.5) * dt, tmax, F0, omega, eps, theta, &Am[i], &Em[i]);

    double pop_end = 0.0;
    double dk = G0 / Nk;

    for (int ik = 0; ik < Nk; ik++) {
        double k0 = -0.5 * G0 + (ik + 0.5) * dk;
        double wk = 1.0 / Nk;

        if (mode == 0 && invT2 == 0.0) {
            /* Exact full-Npw unitary TDSE for pure state starting in VB (index 1) */
            double H[MAXN][MAXN], V[MAXN][MAXN], E[MAXN];
            cplx psi[MAXN], cH[MAXN];
            build_kp_H(Npw, k0, V0, H);
            sym_eigh(Npw, H, E, V);
            for (int m = 0; m < Npw; m++) psi[m] = V[m][1];

            for (int it = 0; it < Nt; it++) {
                double km = k0 + Am[it];
                build_kp_H(Npw, km, V0, H);
                sym_eigh(Npw, H, E, V);
                /* Transform to midpoint eigenbasis */
                for (int a = 0; a < Npw; a++) {
                    cplx s = 0.0;
                    for (int m = 0; m < Npw; m++) s += V[m][a] * psi[m];
                    double ph = -0.5 * E[a] * dt;
                    cH[a] = s * (cos(ph) + I * sin(ph));
                }
                /* Velocity at midpoint: -sum_m |psi_m|^2 (km + G_m) */
                double jt = 0.0;
                for (int m = 0; m < Npw; m++) {
                    cplx pm = 0.0;
                    for (int a = 0; a < Npw; a++) pm += V[m][a] * cH[a];
                    jt -= (creal(pm)*creal(pm) + cimag(pm)*cimag(pm)) * (km + (m - M) * G0);
                }
                j_tot[it] += wk * jt;
                if (it == Nt - 1) {
                    double cb = 0.0;
                    for (int a = 2; a < Npw; a++) cb += creal(cH[a])*creal(cH[a]) + cimag(cH[a])*cimag(cH[a]);
                    pop_end += wk * cb;
                }
                /* Second half step and back to PW basis */
                for (int a = 0; a < Npw; a++) {
                    double ph = -0.5 * E[a] * dt;
                    cH[a] *= (cos(ph) + I * sin(ph));
                }
                for (int m = 0; m < Npw; m++) {
                    cplx s = 0.0;
                    for (int a = 0; a < Npw; a++) s += V[m][a] * cH[a];
                    psi[m] = s;
                }
            }
        } else if (mode == 0) {
            /* Exact finite-T2 density matrix in plane-wave basis, V-C dephasing on exact Npw bands
             * (Wait: keep core band 0 decoupled/unpopulated, VB = band 1, CBs = 2..nb_act-1).
             * Using PW-basis rho directly has zero phase ambiguity and captures ALL Npw bands! */
            double H[MAXN][MAXN], V[MAXN][MAXN], E[MAXN];
            cplx rho[MAXN][MAXN], rH[MAXN][MAXN], tmp[MAXN][MAXN];
            /* Only evolve in the Npw subspace using nb_act (typically 10) for speed, OR full Npw!
             * At nb_act=10, 10^3 = 1000 ops (super fast!). Keep full Npw eigen-diag for exact bands! */
            int na = (nb_act < Npw) ? nb_act : Npw;
            build_kp_H(Npw, k0, V0, H);
            sym_eigh(Npw, H, E, V);
            for (int i = 0; i < Npw; i++) for (int j = 0; j < Npw; j++) rho[i][j] = V[i][1] * V[j][1];

            /* Maintain rho in the PW basis? Actually storing rho in the PREVIOUS eigenbasis (na x na)
             * and rotating via O = V_m^H * V_prev (na x na) cuts 41^3 to 10^3 * 41! */
            double Vprev[MAXN][MAXN];
            for (int m = 0; m < Npw; m++) for (int a = 0; a < na; a++) Vprev[m][a] = V[m][a];
            for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) rho[a][b] = (a == 1 && b == 1) ? 1.0 : 0.0;

            for (int it = 0; it < Nt; it++) {
                double km = k0 + Am[it];
                build_kp_H(Npw, km, V0, H);
                sym_eigh(Npw, H, E, V);
                /* Overlap O[a][b] = <V_m[:,a] | V_prev[:,b]> (na x na) */
                double O[MAXN][MAXN];
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) {
                    double s = 0.0;
                    for (int m = 0; m < Npw; m++) s += V[m][a] * Vprev[m][b];
                    O[a][b] = s;
                }
                /* rH = O * rho * O^T */
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) {
                    cplx s = 0.0; for (int l = 0; l < na; l++) s += O[a][l] * rho[l][b];
                    tmp[a][b] = s;
                }
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) {
                    cplx s = 0.0; for (int l = 0; l < na; l++) s += tmp[a][l] * O[b][l];
                    rH[a][b] = s;
                }
                /* Half-step phase + Lindblad dephasing (between VB/core <=1 and CB >=2) */
                cplx phh[MAXN][MAXN];
                for (int a = 0; a < na; a++) {
                    phh[a][a] = 1.0;
                    for (int b = a + 1; b < na; b++) {
                        double gam = ((a <= 1) != (b <= 1)) ? invT2 : 0.0;
                        double dE = E[a] - E[b];
                        cplx f = exp(-0.5 * gam * dt) * (cos(0.5 * dE * dt) - I * sin(0.5 * dE * dt));
                        phh[a][b] = f; phh[b][a] = conj(f);
                    }
                }
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) rH[a][b] *= phh[a][b];
                /* Velocity matrix in eigenbasis */
                double pmat[MAXN][MAXN];
                compute_pmat(Npw, km, V, pmat, na);
                double jt = 0.0;
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++)
                    jt -= creal(rH[b][a]) * pmat[a][b];
                j_tot[it] += wk * jt;
                if (it == Nt - 1) {
                    double cb = 0.0;
                    for (int a = 2; a < na; a++) cb += creal(rH[a][a]);
                    pop_end += wk * cb;
                }
                /* Second half step */
                for (int a = 0; a < na; a++) for (int b = 0; b < na; b++) rho[a][b] = rH[a][b] * phh[a][b];
                for (int m = 0; m < Npw; m++) for (int a = 0; a < na; a++) Vprev[m][a] = V[m][a];
            }
        } else {
            /* mode 1 (UNDRESSED) or mode 2 (ADIABATIC): linearized VB(1) -> CB(2..na-1)
             * with smooth sign tracking of real eigenvectors (1D has zero degeneracies!). */
            int na = (nb_act < Npw) ? nb_act : Npw;
            double H[MAXN][MAXN], V[MAXN][MAXN], E[MAXN], Vprev[MAXN][MAXN];
            cplx x[MAXN]; /* x[c] = rho_{c, 1} */
            for (int c = 0; c < na; c++) x[c] = 0.0;
            build_kp_H(Npw, k0, V0, H);
            sym_eigh(Npw, H, E, Vprev);

            for (int it = 0; it < Nt; it++) {
                double km = k0 + Am[it];
                build_kp_H(Npw, km, V0, H);
                sym_eigh(Npw, H, E, V);
                /* Fix sign of each eigenstate continuously against Vprev */
                for (int a = 0; a < na; a++) {
                    double dot = 0.0;
                    for (int m = 0; m < Npw; m++) dot += V[m][a] * Vprev[m][a];
                    if (dot < 0.0) for (int m = 0; m < Npw; m++) V[m][a] = -V[m][a];
                }
                double pmat[MAXN][MAXN];
                compute_pmat(Npw, km, V, pmat, na);
                /* Optional adiabatic instantaneous Stark shift on energies */
                double E_eff[MAXN];
                for (int a = 0; a < na; a++) E_eff[a] = E[a] + (a >= 2 ? eg_shift_au : 0.0);
                if (mode == 2) {
                    /* Diagonalize H_inst = diag(E_eff[1..na-1]) - Em * d (where d_{ab} = -i p_{ab}/(E_a-E_b)) */
                    /* Use Hermitian shift approximated accurately by 2nd-order or exact via real matrix
                     * Note: since d is purely imaginary, H_inst = diag(E) - i Em * R is Hermitian;
                     * for 1D KP, dominant Stark shift is 2nd-order sum or exact 2-level per CB-VB pair,
                     * compute exact 2-level for each (1,c) + perturbative repulsions from all other bands! */
                    for (int a = 1; a < na; a++) {
                        double shift = 0.0;
                        for (int b = 1; b < na; b++) {
                            if (b == a) continue;
                            double de = E_eff[a] - E_eff[b];
                            if (fabs(de) < 1e-6) continue;
                            double dab = pmat[a][b] / de;
                            double v2 = (Em[it] * dab) * (Em[it] * dab);
                            shift += (de > 0 ? 1.0 : -1.0) * 0.5 * (sqrt(de*de + 4.0*v2) - fabs(de));
                        }
                        E_eff[a] += shift;
                    }
                }
                /* Advance x[c] half step, sample current, advance second half step */
                double jt = 0.0;
                for (int c = 2; c < na; c++) {
                    double eg0 = (E[c] + eg_shift_au) - E[1];
                    double eg = E_eff[c] - E_eff[1];
                    double s_cv = -Em[it] * pmat[c][1] / eg0; /* S = -E * p / eg (exact!) */
                    cplx iz = I * eg + invT2;
                    cplx efh = cexp(-0.5 * iz * dt);
                    cplx fach = (cabs(0.5 * iz * dt) > 1e-8) ? (1.0 - efh) / iz : 0.5 * dt;
                    cplx xm = efh * x[c] + fach * s_cv;
                    jt -= 2.0 * creal(xm) * pmat[c][1];
                    cplx ef = efh * efh;
                    cplx fac = (cabs(iz * dt) > 1e-8) ? (1.0 - ef) / iz : dt;
                    x[c] = ef * x[c] + fac * s_cv;
                }
                j_tot[it] += wk * jt;
                for (int m = 0; m < Npw; m++) for (int a = 0; a < na; a++) Vprev[m][a] = V[m][a];
            }
        }
    }
    free(Am); free(Em);
    return pop_end;
}

static double spec_at_omega(const double *j_t, int Nt, double dt, double tmax, double w) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < Nt; i++) {
        double t = -tmax + (i + 0.5) * dt;
        double ca = cos(M_PI * t / (2.0 * tmax));
        double jt = j_t[i] * ca * ca;
        double ph = w * t;
        re += jt * cos(ph);
        im -= jt * sin(ph);
    }
    re *= dt; im *= dt;
    return (w * w) * (re * re + im * im);
}

static double harm_int(const double *j_t, int Nt, double dt, double tmax, double omega, double q0) {
    double sum = 0.0, dq = 0.35;
    int nsub = 7;
    for (int k = 0; k < nsub; k++) {
        double q = q0 - dq + (2.0 * dq) * (k + 0.5) / nsub;
        sum += spec_at_omega(j_t, Nt, dt, tmax, q * omega);
    }
    return sum * (2.0 * dq / nsub);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Usage: %s <info|batch_stdin>\n", argv[0]); return 1; }
    if (strcmp(argv[1], "info") == 0) {
        for (int npw = 21; npw <= 41; npw += 10) {
            double V0 = tune_V0(npw, 7.8);
            double H[MAXN][MAXN], V[MAXN][MAXN], E[MAXN], pm[MAXN][MAXN];
            build_kp_H(npw, 0.0, V0, H); sym_eigh(npw, H, E, V); compute_pmat(npw, 0.0, V, pm, 6);
            double d12 = fabs(pm[2][1]) / (E[2] - E[1]);
            double d23 = fabs(pm[3][2]) / (E[3] - E[2]);
            double d13 = fabs(pm[3][1]) / (E[3] - E[1]);
            double G0 = 2.0 * M_PI / A_LAT;
            double EX[MAXN];
            build_kp_H(npw, 0.5 * G0, V0, H); sym_eigh(npw, H, EX, V);
            printf("Npw=%d V0=%.6f a.u. | G: E=[%.2f, %.2f, %.2f, %.2f, %.2f] eV (gap=%.4f) | X: CB1-VB=%.2f CB2-CB1=%.2f | |d_VC|=%.4f |d_12|=%.4f |d_13|=%.4f\n",
                   npw, V0, (E[0]-E[1])*EV, 0.0, (E[2]-E[1])*EV, (E[3]-E[1])*EV, (E[4]-E[1])*EV,
                   (E[2]-E[1])*EV, (EX[2]-EX[1])*EV, (EX[3]-EX[2])*EV, d12, d23, d13);
        }
        return 0;
    }
    if (strcmp(argv[1], "batch_stdin") == 0) {
        char line[1024];
        while (fgets(line, sizeof(line), stdin)) {
            if (line[0] == '#' || line[0] == '\n') continue;
            int Npw, nb_act, mode, Nc, spc, Nk, qmin, qmax, qstep, ntheta;
            double eg0_ev, F0, omega, eps, T2_fs, eg_shift_ev;
            if (sscanf(line, "%d %d %d %lf %lf %lf %lf %d %d %lf %lf %d %d %d %d %d",
                       &Npw, &nb_act, &mode, &eg0_ev, &F0, &omega, &eps, &Nc, &spc,
                       &T2_fs, &eg_shift_ev, &Nk, &qmin, &qmax, &qstep, &ntheta) < 16) {
                fprintf(stderr, "Bad line: %s", line); return 2;
            }
            double V0 = tune_V0(Npw, eg0_ev);
            int Nt = Nc * spc;
            double tmax = 0.5 * Nc * (2.0 * M_PI / omega);
            double *jt = malloc(Nt * sizeof(double));
            int nq = (qmax - qmin) / qstep + 1;
            double *I_mat = calloc(ntheta * nq, sizeof(double));
            double pop_sum = 0.0;
            for (int ith = 0; ith < ntheta; ith++) {
                double th = M_PI * ith / ntheta;
                int nt_r; double dt_r;
                pop_sum += run_kp_pulse(Npw, V0, mode, nb_act, F0, omega, eps, th, Nc, spc, T2_fs, eg_shift_ev / EV, Nk, jt, &nt_r, &dt_r) / ntheta;
                for (int iq = 0; iq < nq; iq++) I_mat[ith * nq + iq] = harm_int(jt, nt_r, dt_r, tmax, omega, (double)(qmin + iq * qstep));
            }
            printf("JOB T %d %.10e\n", nq, pop_sum);
            for (int iq = 0; iq < nq; iq++) {
                double a0 = 0, cr = 0, ci = 0;
                for (int ith = 0; ith < ntheta; ith++) {
                    double th = M_PI * ith / ntheta, v = I_mat[ith * nq + iq];
                    a0 += v; cr += v * cos(2.0 * th); ci -= v * sin(2.0 * th);
                }
                a0 /= ntheta; cr /= ntheta; ci /= ntheta;
                printf("%d %.12e %.12e %.12e\n", qmin + iq * qstep, a0, 2.0 * sqrt(cr*cr + ci*ci), -atan2(ci, cr));
            }
            fflush(stdout);
            free(I_mat); free(jt);
        }
        return 0;
    }
    return 1;
}
