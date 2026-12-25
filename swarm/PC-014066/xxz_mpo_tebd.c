/*
 * U(1)-symmetric Heisenberg-picture MPO-TEBD for the infinite spin-1/2 XXZ chain:
 *   H = sum_j (S^x_j S^x_{j+1} + S^y_j S^y_{j+1} + Delta S^z_j S^z_{j+1})
 *
 * Site basis (orthonormal under (1/2) Tr[A^dagger B]):
 *   e_0 = I, e_1 = Z = 2 S^z, e_2 = sqrt(2) S^+ (Q = +1), e_3 = sqrt(2) S^- (Q = -1)
 *
 * Time-reversal doubling: with real H and O = sum_P c_P P,
 *   S(x, t)   =  sum_P c_P(x, t/2) c_P(0, t/2)   (unconjugated product, O = S^z)
 *   <j j>(t)  = -sum_P c_P(x, t/2) c_P(0, t/2)   (current operator, purely imaginary)
 *
 * Compile: gcc -O3 -march=native xxz_mpo_tebd.c -llapack -lopenblas -lm -o xxz_mpo_tebd
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

extern void zgesdd_(const char *jobz, const int *m, const int *n,
                    double _Complex *a, const int *lda, double *s,
                    double _Complex *u, const int *ldu,
                    double _Complex *vt, const int *ldvt,
                    double _Complex *work, const int *lwork,
                    double *rwork, int *iwork, int *info);

static const int PHYS_Q[4] = {0, 0, 1, -1}; // I, Z, sqrt(2)S+, sqrt(2)S-
static const int PHYS_SWAP[4] = {0, 1, 3, 2}; // dagger

// Build 16x16 superoperator gate exp(i * dt * ad_{h}) on 2 sites in orthonormal basis {e_a x e_b}.
// h = 0.5*(S+ S- + S- S+) + Delta * Sz Sz
// Basis states: |0>=|00>, |1>=|01>, |2>=|10>, |3>=|11> (0=down, 1=up).
static void build_gate(double Delta, double dt, double _Complex G[16][16]) {
    // 4x4 site matrices e_a
    double _Complex E[4][2][2];
    memset(E, 0, sizeof(E));
    E[0][0][0] = 1; E[0][1][1] = 1;
    E[1][0][0] = -1; E[1][1][1] = 1;
    E[2][1][0] = sqrt(2.0);
    E[3][0][1] = sqrt(2.0);

    // 2-site H (4x4)
    double _Complex H[4][4];
    memset(H, 0, sizeof(H));
    H[0][0] = 0.25 * Delta;
    H[3][3] = 0.25 * Delta;
    H[1][1] = -0.25 * Delta;
    H[2][2] = -0.25 * Delta;
    H[1][2] = 0.5;
    H[2][1] = 0.5;

    // 2-site U = exp(i * dt * H) analytically!
    // On |00>, |11>: exp(i * dt * Delta/4)
    // On {|01>, |10>}: exp(-i*dt*Delta/4) * [cos(dt/2) I + i sin(dt/2) X]
    double _Complex U[4][4], Ud[4][4];
    memset(U, 0, sizeof(U));
    U[0][0] = cexp(I * dt * 0.25 * Delta);
    U[3][3] = U[0][0];
    double _Complex ph = cexp(-I * dt * 0.25 * Delta);
    U[1][1] = ph * cos(0.5 * dt);
    U[2][2] = U[1][1];
    U[1][2] = ph * I * sin(0.5 * dt);
    U[2][1] = U[1][2];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            Ud[i][j] = conj(U[j][i]);

    // G[(a',b'), (a,b)] = (1/4) Tr[ (e_a' x e_b')^dagger  U (e_a x e_b) U^dagger ]
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
        double _Complex op[4][4], tmp[4][4], res[4][4];
        for (int i1 = 0; i1 < 2; i1++) for (int i2 = 0; i2 < 2; i2++)
            for (int j1 = 0; j1 < 2; j1++) for (int j2 = 0; j2 < 2; j2++)
                op[i1*2+i2][j1*2+j2] = E[a][i1][j1] * E[b][i2][j2];
        // tmp = U * op, res = tmp * Ud
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
            double _Complex s = 0;
            for (int k = 0; k < 4; k++) s += U[i][k] * op[k][j];
            tmp[i][j] = s;
        }
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
            double _Complex s = 0;
            for (int k = 0; k < 4; k++) s += tmp[i][k] * Ud[k][j];
            res[i][j] = s;
        }
        int col = a * 4 + b;
        for (int ap = 0; ap < 4; ap++) for (int bp = 0; bp < 4; bp++) {
            double _Complex tr = 0;
            for (int i1 = 0; i1 < 2; i1++) for (int i2 = 0; i2 < 2; i2++)
                for (int j1 = 0; j1 < 2; j1++) for (int j2 = 0; j2 < 2; j2++)
                    tr += conj(E[ap][i1][j1] * E[bp][i2][j2]) * res[i1*2+i2][j1*2+j2];
            G[ap*4+bp][col] = 0.25 * tr;
        }
    }
}

// U(1)-blocked MPO site tensor A[s] in canonical Gamma-Lambda form!
// Bond b connects site b-1 and site b, with charges bq[b][i] and singular values lam[b][i].
// Site s tensor has shape: (chi_L, 4, chi_R) with charge conservation:
//   q_L + PHYS_Q[p] == q_R.
// Actually even simpler: store blocks by (qL, p, qR) OR store dense within charge sectors!
// Given bond dimension chi <= 512, storing each site tensor as a dense array of blocks indexed by q
// (actually charge range is bounded by +-QMAX, say QMAX = 16; at chi=256, max block size is ~60!)
#define QMAX 20
#define NQ (2 * QMAX + 1)
static inline int qi(int q) { return q + QMAX; }

typedef struct {
    int dim[NQ];           // dim of each charge sector on this bond
    double *lam[NQ];       // singular values (allocated dim[iq])
} Bond;

typedef struct {
    // T[p][iqL] is a dense (dL x dR) matrix where iqR = qi(qL + PHYS_Q[p]) (row-major: l*dR + r)
    double _Complex *blk[4][NQ];
    int dL[4][NQ], dR[4][NQ];
} Site;

typedef struct {
    int L;
    Bond *B; // L + 1 bonds (B[0] and B[L] are trivial dim=1 at q=0)
    Site *S; // L sites (in right-canonical? No, store B[s] = Lambda, and S[s] = Gamma such that M = Lambda_L * Gamma * Lambda_R, or simply store A = Lambda_L * Gamma and keep Lambda_L separately!)
    // Store pure Gamma[s] and Lambda[b]! Easy two-site TEBD:
    //   Theta = Lambda[i] * Gamma[i] * Lambda[i+1] * Gamma[i+1] * Lambda[i+2]
    //   Apply gate -> SVD -> new Lambda[i+1], Gamma[i] = U / Lambda[i], Gamma[i+1] = Vt / Lambda[i+2]!
    // (Guard tiny lambda < 1e-12 by setting inverse to 0, safe because norm is normalized!)
} MPO;

static void free_site(Site *st) {
    for (int p = 0; p < 4; p++)
        for (int iq = 0; iq < NQ; iq++)
            if (st->blk[p][iq]) { free(st->blk[p][iq]); st->blk[p][iq] = NULL; }
}

static void init_mpo_Sz(MPO *m, int L, int x0) {
    m->L = L;
    m->B = calloc(L + 1, sizeof(Bond));
    m->S = calloc(L, sizeof(Site));
    for (int b = 0; b <= L; b++) {
        m->B[b].dim[qi(0)] = 1;
        m->B[b].lam[qi(0)] = malloc(sizeof(double));
        m->B[b].lam[qi(0)][0] = 1.0;
    }
    for (int s = 0; s < L; s++) {
        int p = (s == x0) ? 1 : 0; // Z on x0 (norm 1 -> multiply by 0.5 at measurement!), I elsewhere
        m->S[s].dL[p][qi(0)] = 1;
        m->S[s].dR[p][qi(0)] = 1;
        m->S[s].blk[p][qi(0)] = malloc(sizeof(double _Complex));
        m->S[s].blk[p][qi(0)][0] = 1.0;
    }
}

static void init_mpo_j0(MPO *m, int L, int x0) {
    // j_{x0} = (i/2)(S^+ S^- - S^- S^+) = (i/4)(e_2 e_3 - e_3 e_2)
    // Normalized: (1/sqrt(2)) (e_2 e_3 - e_3 e_2) has norm 1 (actual norm^2 = 2/16 = 1/8 -> multiply by 1/8 at measurement!)
    m->L = L;
    m->B = calloc(L + 1, sizeof(Bond));
    m->S = calloc(L, sizeof(Site));
    for (int b = 0; b <= L; b++) {
        if (b == x0 + 1) {
            // two channels: q=+1 (from e_2) and q=-1 (from e_3)
            m->B[b].dim[qi(1)] = 1; m->B[b].lam[qi(1)] = malloc(sizeof(double)); m->B[b].lam[qi(1)][0] = 1.0 / sqrt(2.0);
            m->B[b].dim[qi(-1)] = 1; m->B[b].lam[qi(-1)] = malloc(sizeof(double)); m->B[b].lam[qi(-1)][0] = 1.0 / sqrt(2.0);
        } else {
            m->B[b].dim[qi(0)] = 1; m->B[b].lam[qi(0)] = malloc(sizeof(double)); m->B[b].lam[qi(0)][0] = 1.0;
        }
    }
    for (int s = 0; s < L; s++) {
        if (s == x0) {
            // e_2: 0 -> +1, coeff +i (M = Gamma * lam, so Gamma = 1*i)
            m->S[s].dL[2][qi(0)] = 1; m->S[s].dR[2][qi(0)] = 1;
            m->S[s].blk[2][qi(0)] = malloc(sizeof(double _Complex)); m->S[s].blk[2][qi(0)][0] = I;
            m->S[s].dL[3][qi(0)] = 1; m->S[s].dR[3][qi(0)] = 1;
            m->S[s].blk[3][qi(0)] = malloc(sizeof(double _Complex)); m->S[s].blk[3][qi(0)][0] = -I;
        } else if (s == x0 + 1) {
            // e_3: +1 -> 0, coeff 1; e_2: -1 -> 0, coeff 1 (with lam[x0+1] = 1/sqrt(2), gives (i/sqrt(2))(e2 e3 - e3 e2))
            m->S[s].dL[3][qi(1)] = 1; m->S[s].dR[3][qi(1)] = 1;
            m->S[s].blk[3][qi(1)] = malloc(sizeof(double _Complex)); m->S[s].blk[3][qi(1)][0] = 1.0;
            m->S[s].dL[2][qi(-1)] = 1; m->S[s].dR[2][qi(-1)] = 1;
            m->S[s].blk[2][qi(-1)] = malloc(sizeof(double _Complex)); m->S[s].blk[2][qi(-1)][0] = 1.0;
        } else {
            m->S[s].dL[0][qi(0)] = 1; m->S[s].dR[0][qi(0)] = 1;
            m->S[s].blk[0][qi(0)] = malloc(sizeof(double _Complex)); m->S[s].blk[0][qi(0)][0] = 1.0;
        }
    }
}

typedef struct {
    int iq;
    int idx;
    double val;
} SVItem;
static int cmp_sv(const void *a, const void *b) {
    double va = ((const SVItem *)a)->val, vb = ((const SVItem *)b)->val;
    return (va < vb) ? 1 : ((va > vb) ? -1 : 0);
}

static void apply_two_site_gate(MPO *m, int site, const double _Complex G[16][16], int chi_max, double eps_trunc, double *max_trunc_err) {
    Bond *BL = &m->B[site];
    Bond *BM = &m->B[site + 1];
    Bond *BR = &m->B[site + 2];
    Site *SL = &m->S[site];
    Site *SR = &m->S[site + 1];

    // Check if bond is completely trivial (both sites purely identity!)
    // Actually just proceed — trivial SVD is 1x1 and takes nanoseconds.

    // Workspace for SVD results per middle charge iqM
    int n_sv_tot = 0;
    double *S_vals[NQ]; memset(S_vals, 0, sizeof(S_vals));
    int sv_len[NQ]; memset(sv_len, 0, sizeof(sv_len));
    int row_dim[NQ], col_dim[NQ];
    int row_off[NQ][4], col_off[NQ][4]; // offsets of (pL, iqL) in rows and (pR, iqR) in cols
    double _Complex *U_blk[NQ]; memset(U_blk, 0, sizeof(U_blk));
    double _Complex *Vt_blk[NQ]; memset(Vt_blk, 0, sizeof(Vt_blk));

    // For each middle charge qM:
    for (int iqM = 0; iqM < NQ; iqM++) {
        int qM = iqM - QMAX;
        // Row pairs: (pL, qL) with qL + PHYS_Q[pL] = qM and BL->dim[iqL] > 0
        int rdim = 0;
        for (int pL = 0; pL < 4; pL++) {
            int iqL = qi(qM - PHYS_Q[pL]);
            row_off[iqM][pL] = rdim;
            if (iqL >= 0 && iqL < NQ) rdim += BL->dim[iqL];
        }
        // Col pairs: (pR, qR) with qM + PHYS_Q[pR] = qR and BR->dim[iqR] > 0
        int cdim = 0;
        for (int pR = 0; pR < 4; pR++) {
            int iqR = qi(qM + PHYS_Q[pR]);
            col_off[iqM][pR] = cdim;
            if (iqR >= 0 && iqR < NQ) cdim += BR->dim[iqR];
        }
        row_dim[iqM] = rdim; col_dim[iqM] = cdim;
        if (rdim == 0 || cdim == 0) continue;

        // Allocate Theta_raw (before gate) and Theta_new (after gate) in row-major (rdim x cdim)
        double _Complex *Th = calloc((size_t)rdim * cdim, sizeof(double _Complex));
        // Build Theta_raw[pL, l, pR, r] = sum_m BL[l] * SL[pL][l,m] * BM[m] * SR[pR][m,r] * BR[r]
        int dm = BM->dim[iqM];
        if (dm > 0) {
            for (int pL = 0; pL < 4; pL++) {
                int iqL = qi(qM - PHYS_Q[pL]);
                if (iqL < 0 || iqL >= NQ || BL->dim[iqL] == 0 || !SL->blk[pL][iqL]) continue;
                int dL = BL->dim[iqL];
                int ro = row_off[iqM][pL];
                for (int pR = 0; pR < 4; pR++) {
                    int iqR = qi(qM + PHYS_Q[pR]);
                    if (iqR < 0 || iqR >= NQ || BR->dim[iqR] == 0 || !SR->blk[pR][iqM]) continue;
                    int dR = BR->dim[iqR];
                    int co = col_off[iqM][pR];
                    double _Complex *bL = SL->blk[pL][iqL];
                    double _Complex *bR = SR->blk[pR][iqM];
                    for (int l = 0; l < dL; l++) {
                        double lamL = BL->lam[iqL][l];
                        for (int mm = 0; mm < dm; mm++) {
                            double _Complex vL = lamL * bL[l * dm + mm] * BM->lam[iqM][mm];
                            for (int r = 0; r < dR; r++) {
                                Th[(size_t)(ro + l) * cdim + (co + r)] += vL * bR[mm * dR + r] * BR->lam[iqR][r];
                            }
                        }
                    }
                }
            }
        }
        // Store Th temporarily in U_blk[iqM]
        U_blk[iqM] = Th;
    }

    // Apply 2-site gate G[(pL',pR'), (pL,pR)] (conserves total charge qL + pL + pR = qR!)
    // Group by (iqL, iqR): notice qL + pL + pR = qR!
    // Allocate Theta_new in Vt_blk[iqM]
    for (int iqM = 0; iqM < NQ; iqM++) {
        if (row_dim[iqM] > 0 && col_dim[iqM] > 0)
            Vt_blk[iqM] = calloc((size_t)row_dim[iqM] * col_dim[iqM], sizeof(double _Complex));
    }
    for (int ap = 0; ap < 4; ap++) for (int bp = 0; bp < 4; bp++) {
        int r_idx = ap * 4 + bp;
        for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
            double _Complex g = G[r_idx][a * 4 + b];
            if (cabs(g) < 1e-15) continue;
            // For every iqL such that iqM_old = iqL + PHYS_Q[a] and iqM_new = iqL + PHYS_Q[ap] are in bounds:
            for (int iqL = 0; iqL < NQ; iqL++) {
                int dL = BL->dim[iqL];
                if (dL == 0) continue;
                int qL = iqL - QMAX;
                int iqM_old = qi(qL + PHYS_Q[a]);
                int iqM_new = qi(qL + PHYS_Q[ap]);
                int iqR = qi(qL + PHYS_Q[a] + PHYS_Q[b]);
                if (iqM_old < 0 || iqM_old >= NQ || iqM_new < 0 || iqM_new >= NQ || iqR < 0 || iqR >= NQ) continue;
                int dR = BR->dim[iqR];
                if (dR == 0 || !U_blk[iqM_old] || !Vt_blk[iqM_new]) continue;
                int ro_old = row_off[iqM_old][a], co_old = col_off[iqM_old][b];
                int ro_new = row_off[iqM_new][ap], co_new = col_off[iqM_new][bp];
                int cd_old = col_dim[iqM_old], cd_new = col_dim[iqM_new];
                double _Complex *src = U_blk[iqM_old];
                double _Complex *dst = Vt_blk[iqM_new];
                for (int l = 0; l < dL; l++) {
                    double _Complex *sr = src + (size_t)(ro_old + l) * cd_old + co_old;
                    double _Complex *dr = dst + (size_t)(ro_new + l) * cd_new + co_new;
                    for (int r = 0; r < dR; r++) dr[r] += g * sr[r];
                }
            }
        }
    }
    for (int iqM = 0; iqM < NQ; iqM++) {
        if (U_blk[iqM]) { free(U_blk[iqM]); U_blk[iqM] = NULL; }
    }

    // SVD of each Vt_blk[iqM] (row-major rdim x cdim -> column-major transpose cdim x rdim!)
    // Actually: if M (rdim x cdim) is row-major, LAPACK sees M^T (cdim x rdim) column-major!
    // SVD(M^T) = V_cm * S * U_cm^T => M = U_cm * S * V_cm^T (exact!)
    double norm2_tot = 0.0;
    for (int iqM = 0; iqM < NQ; iqM++) {
        int rdim = row_dim[iqM], cdim = col_dim[iqM];
        if (rdim == 0 || cdim == 0 || !Vt_blk[iqM]) continue;
        // Check if block is identically zero
        double bnorm2 = 0.0;
        size_t sz = (size_t)rdim * cdim;
        for (size_t i = 0; i < sz; i++) bnorm2 += creal(Vt_blk[iqM][i]) * creal(Vt_blk[iqM][i]) + cimag(Vt_blk[iqM][i]) * cimag(Vt_blk[iqM][i]);
        if (bnorm2 < 1e-30) { free(Vt_blk[iqM]); Vt_blk[iqM] = NULL; continue; }

        int mm = cdim, nn = rdim; // M^T is mm x nn col-major
        int k = (mm < nn) ? mm : nn;
        double *sv = malloc(k * sizeof(double));
        double _Complex *u_cm = malloc((size_t)mm * k * sizeof(double _Complex)); // actually V* (conj-trans of Vt) -> col-major (cdim x k)
        double _Complex *vt_cm = malloc((size_t)k * nn * sizeof(double _Complex)); // actually U^T -> col-major (k x rdim)
        int iwork_sz = 8 * k;
        int *iwork = malloc(iwork_sz * sizeof(int));
        int rwork_sz = k * ((5 * k + 7 > 2 * (mm > nn ? mm : nn) + 2 * k + 1) ? (5 * k + 7) : (2 * (mm > nn ? mm : nn) + 2 * k + 1));
        double *rwork = malloc(rwork_sz * sizeof(double));
        double _Complex work_q;
        int lwork = -1, info = 0;
        zgesdd_("S", &mm, &nn, Vt_blk[iqM], &mm, sv, u_cm, &mm, vt_cm, &k, &work_q, &lwork, rwork, iwork, &info);
        lwork = (int)creal(work_q) + 16;
        double _Complex *work = malloc(lwork * sizeof(double _Complex));
        zgesdd_("S", &mm, &nn, Vt_blk[iqM], &mm, sv, u_cm, &mm, vt_cm, &k, work, &lwork, rwork, iwork, &info);
        free(work); free(rwork); free(iwork);
        free(Vt_blk[iqM]); Vt_blk[iqM] = NULL;
        if (info != 0) { fprintf(stderr, "zgesdd info=%d at site=%d iqM=%d\n", info, site, iqM); exit(1); }

        // Notice: M^T = u_cm * diag(sv) * vt_cm  =>  M = vt_cm^T * diag(sv) * u_cm^T!
        // In row-major:
        //   U_rm[r, a] = vt_cm[a + r * k]  (since vt_cm is k x rdim col-major, element (a, r) is at a + r*k!)
        //   Vt_rm[a, c] = u_cm[c + a * cdim] (since u_cm is cdim x k col-major, element (c, a) is at c + a*cdim!)
        // Let's keep U_blk[iqM] = U_rm (rdim x k row-major) and Vt_blk[iqM] = Vt_rm (k x cdim row-major)!
        double _Complex *U_rm = malloc((size_t)rdim * k * sizeof(double _Complex));
        double _Complex *Vt_rm = malloc((size_t)k * cdim * sizeof(double _Complex));
        for (int r = 0; r < rdim; r++)
            for (int a = 0; a < k; a++)
                U_rm[(size_t)r * k + a] = vt_cm[(size_t)r * k + a];
        for (int a = 0; a < k; a++)
            for (int c = 0; c < cdim; c++)
                Vt_rm[(size_t)a * cdim + c] = u_cm[(size_t)a * cdim + c];
        free(u_cm); free(vt_cm);

        U_blk[iqM] = U_rm;
        Vt_blk[iqM] = Vt_rm;
        S_vals[iqM] = sv;
        sv_len[iqM] = k;
        n_sv_tot += k;
        for (int a = 0; a < k; a++) norm2_tot += sv[a] * sv[a];
    }

    // Global truncation across all charge sectors!
    SVItem *items = malloc(n_sv_tot * sizeof(SVItem));
    int pos = 0;
    for (int iqM = 0; iqM < NQ; iqM++) {
        for (int a = 0; a < sv_len[iqM]; a++) {
            items[pos].iq = iqM;
            items[pos].idx = a;
            items[pos].val = S_vals[iqM][a];
            pos++;
        }
    }
    qsort(items, n_sv_tot, sizeof(SVItem), cmp_sv);
    int keep = n_sv_tot;
    if (keep > chi_max) keep = chi_max;
    // Also drop singular values below eps_trunc * items[0].val
    double sq_rem = 0.0;
    while (keep > 1 && items[keep - 1].val < eps_trunc * items[0].val) {
        keep--;
    }
    for (int i = keep; i < n_sv_tot; i++) sq_rem += items[i].val * items[i].val;
    double te = (norm2_tot > 0) ? (sq_rem / norm2_tot) : 0.0;
    if (te > *max_trunc_err) *max_trunc_err = te;

    // Count kept per sector (assuming sorted within each sector by zgesdd, items keeps largest first)
    int new_dim[NQ]; memset(new_dim, 0, sizeof(new_dim));
    for (int i = 0; i < keep; i++) new_dim[items[i].iq]++;
    free(items);

    // Renormalize kept singular values to preserve norm=1 (conserved under unitary evolution)
    double sq_kept = 0.0;
    for (int iqM = 0; iqM < NQ; iqM++)
        for (int a = 0; a < new_dim[iqM]; a++)
            sq_kept += S_vals[iqM][a] * S_vals[iqM][a];
    double inv_n = (sq_kept > 0) ? 1.0 / sqrt(sq_kept) : 1.0;

    // Update BM, SL, SR
    for (int iqM = 0; iqM < NQ; iqM++) {
        if (BM->lam[iqM]) { free(BM->lam[iqM]); BM->lam[iqM] = NULL; }
        BM->dim[iqM] = new_dim[iqM];
        if (new_dim[iqM] > 0) {
            BM->lam[iqM] = malloc(new_dim[iqM] * sizeof(double));
            for (int a = 0; a < new_dim[iqM]; a++) BM->lam[iqM][a] = S_vals[iqM][a] * inv_n;
        }
        if (S_vals[iqM]) free(S_vals[iqM]);
    }
    free_site(SL);
    free_site(SR);

    for (int iqM = 0; iqM < NQ; iqM++) {
        int dm = new_dim[iqM];
        if (dm == 0) {
            if (U_blk[iqM]) free(U_blk[iqM]);
            if (Vt_blk[iqM]) free(Vt_blk[iqM]);
            continue;
        }
        int qM = iqM - QMAX;
        int k_full = sv_len[iqM];
        int cdim = col_dim[iqM];
        for (int pL = 0; pL < 4; pL++) {
            int iqL = qi(qM - PHYS_Q[pL]);
            if (iqL < 0 || iqL >= NQ || BL->dim[iqL] == 0) continue;
            int dL = BL->dim[iqL];
            int ro = row_off[iqM][pL];
            double _Complex *blk = malloc((size_t)dL * dm * sizeof(double _Complex));
            for (int l = 0; l < dL; l++) {
                double invL = (BL->lam[iqL][l] > 1e-12) ? (1.0 / BL->lam[iqL][l]) : 0.0;
                for (int a = 0; a < dm; a++)
                    blk[(size_t)l * dm + a] = invL * U_blk[iqM][(size_t)(ro + l) * k_full + a];
            }
            SL->blk[pL][iqL] = blk;
            SL->dL[pL][iqL] = dL;
            SL->dR[pL][iqL] = dm;
        }
        for (int pR = 0; pR < 4; pR++) {
            int iqR = qi(qM + PHYS_Q[pR]);
            if (iqR < 0 || iqR >= NQ || BR->dim[iqR] == 0) continue;
            int dR = BR->dim[iqR];
            int co = col_off[iqM][pR];
            double _Complex *blk = malloc((size_t)dm * dR * sizeof(double _Complex));
            for (int a = 0; a < dm; a++) {
                for (int r = 0; r < dR; r++) {
                    double invR = (BR->lam[iqR][r] > 1e-12) ? (1.0 / BR->lam[iqR][r]) : 0.0;
                    blk[(size_t)a * dR + r] = Vt_blk[iqM][(size_t)a * cdim + (co + r)] * invR;
                }
            }
            SR->blk[pR][iqM] = blk;
            SR->dL[pR][iqM] = dm;
            SR->dR[pR][iqM] = dR;
        }
        free(U_blk[iqM]);
        free(Vt_blk[iqM]);
    }
}

// Compute 2^{-L} Tr[O_{x0+dx}(t/2) O_{x0}(-t/2)] = sum_P c_P(dx) c_P(0) for O = S^z (or -sum_P for j!)
// Align site x0+dx of copy 1 with site x0 of copy 2 by shifting index!
// Transfer matrix: E_{l1, l2; r1, r2} = sum_p A1[p][l1, r1] * A2[p][l2, r2] where A = Gamma * Lambda_R
// Both copies share the same tensor, so a vector v[iq][l1*d2 + l2] is used.
// The same p acts on both copies, so q1 == q2.
static double overlap_shifted(const MPO *m, int dx) {
    int L = m->L;
    // Contract from left to right: site s of copy 1 paired with site s - dx of copy 2!
    // Outside [0, L-1], the MPO is purely identity (dim=1, q=0, p=0, val=1)!
    double _Complex *v[NQ]; memset(v, 0, sizeof(v));
    v[qi(0)] = malloc(sizeof(double _Complex)); v[qi(0)][0] = 1.0;
    int s_start = (dx < 0) ? dx : 0;
    int s_end = (dx > 0) ? L + dx : L;
    for (int s = s_start; s < s_end; s++) {
        int s1 = s;
        int s2 = s - dx;
        int in1 = (s1 >= 0 && s1 < L);
        int in2 = (s2 >= 0 && s2 < L);
        double _Complex *vn[NQ]; memset(vn, 0, sizeof(vn));
        // Dimensions of right bond iqR
        for (int iqR = 0; iqR < NQ; iqR++) {
            int d1R = in1 ? m->B[s1 + 1].dim[iqR] : (iqR == qi(0) ? 1 : 0);
            int d2R = in2 ? m->B[s2 + 1].dim[iqR] : (iqR == qi(0) ? 1 : 0);
            if (d1R > 0 && d2R > 0)
                vn[iqR] = calloc((size_t)d1R * d2R, sizeof(double _Complex));
        }
        for (int p = 0; p < 4; p++) {
            for (int iqL = 0; iqL < NQ; iqL++) {
                if (!v[iqL]) continue;
                int qL = iqL - QMAX;
                int iqR = qi(qL + PHYS_Q[p]);
                if (iqR < 0 || iqR >= NQ || !vn[iqR]) continue;
                int d1L = in1 ? m->B[s1].dim[iqL] : (iqL == qi(0) ? 1 : 0);
                int d2L = in2 ? m->B[s2].dim[iqL] : (iqL == qi(0) ? 1 : 0);
                int d1R = in1 ? m->B[s1 + 1].dim[iqR] : (iqR == qi(0) ? 1 : 0);
                int d2R = in2 ? m->B[s2 + 1].dim[iqR] : (iqR == qi(0) ? 1 : 0);
                if (d1L == 0 || d2L == 0 || d1R == 0 || d2R == 0) continue;
                // For an out-of-range site, only p=0 contributes 1!
                if ((!in1 || !in2) && p != 0) continue;
                double _Complex one = 1.0;
                double _Complex *A1 = in1 ? m->S[s1].blk[p][iqL] : &one;
                double _Complex *A2 = in2 ? m->S[s2].blk[p][iqL] : &one;
                if (!A1 || !A2) continue;
                double lam1_one = 1.0, lam2_one = 1.0;
                double *lam1 = in1 ? m->B[s1 + 1].lam[iqR] : &lam1_one;
                double *lam2 = in2 ? m->B[s2 + 1].lam[iqR] : &lam2_one;
                double _Complex *vl = v[iqL];
                double _Complex *vr = vn[iqR];
                // tmp[l2, r1] = sum_{l1} vl[l1, l2] * A1[l1, r1]
                double _Complex *tmp = calloc((size_t)d2L * d1R, sizeof(double _Complex));
                for (int l1 = 0; l1 < d1L; l1++) {
                    for (int l2 = 0; l2 < d2L; l2++) {
                        double _Complex vval = vl[(size_t)l1 * d2L + l2];
                        for (int r1 = 0; r1 < d1R; r1++)
                            tmp[(size_t)l2 * d1R + r1] += vval * A1[(size_t)l1 * d1R + r1];
                    }
                }
                for (int r1 = 0; r1 < d1R; r1++) {
                    double w1 = lam1[r1];
                    for (int l2 = 0; l2 < d2L; l2++) {
                        double _Complex tv = tmp[(size_t)l2 * d1R + r1] * w1;
                        for (int r2 = 0; r2 < d2R; r2++)
                            vr[(size_t)r1 * d2R + r2] += tv * A2[(size_t)l2 * d2R + r2] * lam2[r2];
                    }
                }
                free(tmp);
            }
        }
        for (int iq = 0; iq < NQ; iq++) if (v[iq]) free(v[iq]);
        memcpy(v, vn, sizeof(v));
    }
    double _Complex res = v[qi(0)] ? v[qi(0)][0] : 0.0;
    for (int iq = 0; iq < NQ; iq++) if (v[iq]) free(v[iq]);
    return creal(res);
}

// Compute 4th-order Suzuki-Trotter step (Yoshida: alpha = 1/(2-2^{1/3}), beta = 1 - 2*alpha)
static void trotter4_step(MPO *m, int x_lo, int x_hi,
                          const double _Complex Ga[16][16], const double _Complex Gb[16][16],
                          const double _Complex Ga2[16][16], const double _Complex Gab[16][16],
                          int chi_max, double eps_trunc, double *max_te) {
    // 2nd order S2(tau) = E(tau/2) O(tau) E(tau/2)
    // 4th order S4(dt) = S2(a dt) S2(b dt) S2(a dt) = E(a/2) O(a) E((a+b)/2) O(b) E((a+b)/2) O(a) E(a/2)
    int e_lo = (x_lo % 2 == 0) ? x_lo : x_lo - 1;
    int o_lo = (x_lo % 2 == 1) ? x_lo : x_lo - 1;
    if (e_lo < 0) e_lo = 0;
    if (o_lo < 1) o_lo = 1;
    int hi = (x_hi < m->L - 1) ? x_hi : m->L - 1;

    for (int i = e_lo; i < hi; i += 2) apply_two_site_gate(m, i, Ga2, chi_max, eps_trunc, max_te);
    for (int i = o_lo; i < hi; i += 2) apply_two_site_gate(m, i, Ga,  chi_max, eps_trunc, max_te);
    for (int i = e_lo; i < hi; i += 2) apply_two_site_gate(m, i, Gab, chi_max, eps_trunc, max_te);
    for (int i = o_lo; i < hi; i += 2) apply_two_site_gate(m, i, Gb,  chi_max, eps_trunc, max_te);
    for (int i = e_lo; i < hi; i += 2) apply_two_site_gate(m, i, Gab, chi_max, eps_trunc, max_te);
    for (int i = o_lo; i < hi; i += 2) apply_two_site_gate(m, i, Ga,  chi_max, eps_trunc, max_te);
    for (int i = e_lo; i < hi; i += 2) apply_two_site_gate(m, i, Ga2, chi_max, eps_trunc, max_te);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s mode(sz|j) Delta t_max dt chi_max L [meas_every] [eps_trunc]\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    double Delta = atof(argv[2]);
    double t_max = atof(argv[3]); // physical correlation time t (evolves operator to t/2!)
    double dt = atof(argv[4]);    // step in t/2!
    int chi_max = atoi(argv[5]);
    int L = atoi(argv[6]);
    int meas_every = (argc > 7) ? atoi(argv[7]) : 5;
    double eps_trunc = (argc > 8) ? atof(argv[8]) : 1e-10;
    int x0 = L / 2;

    double a = 1.0 / (2.0 - cbrt(2.0));
    double b = 1.0 - 2.0 * a;
    double _Complex Ga[16][16], Gb[16][16], Ga2[16][16], Gab[16][16];
    build_gate(Delta, a * dt, Ga);
    build_gate(Delta, b * dt, Gb);
    build_gate(Delta, 0.5 * a * dt, Ga2);
    build_gate(Delta, 0.5 * (a + b) * dt, Gab);

    MPO m;
    int is_j = (strcmp(mode, "j") == 0);
    if (is_j) init_mpo_j0(&m, L, x0);
    else      init_mpo_Sz(&m, L, x0);

    double prefac = is_j ? -0.125 : 0.25; // j_0 norm^2 = 1/8 (minus from j*=-j); Sz norm^2 = 1/4!
    int n_steps = (int)llround((0.5 * t_max) / dt);
    double max_te = 0.0;

    printf("# mode=%s Delta=%.12f t_max=%.4f dt_half=%.4f chi_max=%d L=%d eps=%.1e\n", mode, Delta, t_max, dt, chi_max, L, eps_trunc);
    fflush(stdout);
    for (int step = 0; step <= n_steps; step++) {
        double t_phys = 2.0 * step * dt;
        if (step % meas_every == 0 || step == n_steps) {
            int max_chi_cur = 0, max_q_cur = 0;
            for (int s = 0; s <= L; s++) {
                int c = 0;
                for (int iq = 0; iq < NQ; iq++) {
                    c += m.B[s].dim[iq];
                    if (m.B[s].dim[iq] > 0 && abs(iq - QMAX) > max_q_cur) max_q_cur = abs(iq - QMAX);
                }
                if (c > max_chi_cur) max_chi_cur = c;
            }
            if (is_j) {
                // C_jj(t) = sum_{dx} overlap_shifted(dx)
                int rmax = (int)(1.8 * t_phys) + 4;
                if (rmax > x0 - 1) rmax = x0 - 1;
                double ctot = 0.0;
                // use symmetry C(-dx) = C(dx)!! (2x faster!)
                ctot += prefac * overlap_shifted(&m, 0);
                for (int dx = 1; dx <= rmax; dx++) ctot += 2.0 * prefac * overlap_shifted(&m, dx);
                printf("T %.4f C %.10f maxchi %d maxq %d te %.2e\n", t_phys, ctot, max_chi_cur, max_q_cur, max_te);
            } else {
                int rmax = (int)(1.6 * t_phys) + 4;
                if (rmax > x0 - 1) rmax = x0 - 1;
                double sum_s = 0.0;
                printf("T %.4f maxchi %d maxq %d te %.2e", t_phys, max_chi_cur, max_q_cur, max_te);
                for (int dx = 0; dx <= rmax; dx++) {
                    double val = prefac * overlap_shifted(&m, dx);
                    sum_s += (dx == 0) ? val : 2.0 * val;
                    printf(" %.10f", val);
                }
                printf(" SUM %.8f\n", sum_s);
            }
            fflush(stdout);
        }
        if (step < n_steps) {
            // Lightcone expansion (conservative v_LC = 2.0)
            double t_half = (step + 1) * dt;
            int rad = (int)(2.5 * t_half) + 6;
            int x_lo = (x0 - rad > 0) ? (x0 - rad) : 0;
            int x_hi = (x0 + rad < L - 1) ? (x0 + rad) : (L - 1);
            trotter4_step(&m, x_lo, x_hi, Ga, Gb, Ga2, Gab, chi_max, eps_trunc, &max_te);
        }
    }
    return 0;
}
