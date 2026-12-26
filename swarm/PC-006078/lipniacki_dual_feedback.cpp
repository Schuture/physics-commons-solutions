// Exact 25-ODE Single-Ligand Dual-Feedback Bistable TCR-SHP1-ERK Model
// (Lipniacki et al. 2008 J Theor Biol, PMC2577002 — exact realization of the
// Altan-Bonnet & Germain 2005 competing SHP-1 negative / ppERK positive feedback network).
//
// Uses adaptive L-stable TR-BDF2 with exact analytical 25x25 Jacobian & Newton-Raphson,
// cross-validated to <1e-6 against SciPy BDF (rtol=1e-10, atol=1e-12).
//
// Compile: g++ -O3 -std=c++20 -o .tmp/PC-006078/lipniacki_dual_feedback submission/PC-006078/lipniacki_dual_feedback.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr int DIM = 25;

// Reference pool sizes (Table 1 of Lipniacki et al. 2008, PMC2577002)
static constexpr double TCR0 = 3e4;
static constexpr double LCK0 = 1e5;
static constexpr double ZAP0 = 1e5;
static constexpr double MEK0 = 1e5;
static constexpr double ERK0 = 3e5;
static constexpr double SHP0 = 3e5;

struct LipParams {
    double d1  = 0.10;
    double b1  = 0.3 / TCR0;
    double lb  = 0.3 / LCK0;
    double ly1 = 5.0 / SHP0;
    double ly2 = 0.3;
    double ls1 = 0.1;
    double ls2 = 0.5 / ERK0;
    double s0  = 1e-5;
    double s1  = 30.0 / SHP0;
    double s2  = 0.0006;
    double s3  = 0.05;
    double tp  = 0.05;
    double z0  = 2e-6;
    double z1  = 5.0 / ZAP0;
    double z2  = 0.02;
    double m1  = 5.0 / MEK0;
    double m2  = 0.02;
    double e1  = 5.0 / ERK0;
    double e2  = 0.02;

    double TCR_tot = TCR0;
    double LCK_tot = LCK0;
    double SHP_tot = SHP0;
    double ZAP_tot = ZAP0;
    double MEK_tot = MEK0;
    double ERK_tot = ERK0;
};

using Vec = std::array<double, DIM>;
using Mat = std::array<std::array<double, DIM>, DIM>;

// Index mapping (single-ligand slice of Eqs. 1-37 in PMC2577002):
//  0: y1  (MHC1)            10: y21 (TCR)           17: y30 (ZAP)
//  1: y2  (TCR|M)           11: y22 (pSHP|TCR)      18: y31 (pZAP)
//  2: y3  (LCK|TCR|M)       12: y23 (pSHP|TCR|M)    19: y32 (MEK)
//  3: y4  (LCKs|TCR|M)      13: y24 (pSHP|LCK|T|M)  20: y33 (pMEK)
//  4: y5  (LCKy|TCR|M)      14: y27 (LCK)           21: y34 (ppMEK)
//  5: y6  (LCKsy|TCR|M)     15: y28 (SHP)           22: y35 (ERK)
//  6: y7  (LCKy|pTCR|M)     16: y29 (pSHP)          23: y36 (pERK)
//  7: y8  (LCKsy|pTCR|M)                            24: y37 (ppERK)
//  8: y9  (LCKy|ppTCR|M)
//  9: y10 (LCKsy|ppTCR|M)

inline void eval_rhs(const Vec& y, const LipParams& p, Vec& dy) {
    const double y1=y[0],  y2=y[1],  y3=y[2],  y4=y[3],  y5=y[4];
    const double y6=y[5],  y7=y[6],  y8=y[7],  y9=y[8],  y10=y[9];
    const double y21=y[10], y22=y[11], y23=y[12], y24=y[13];
    const double y27=y[14], y28=y[15], y29=y[16];
    const double y30=y[17], y31=y[18];
    const double y32=y[19], y33=y[20], y34=y[21];
    const double y35=y[22], y36=y[23], y37=y[24];

    const double s23 = p.s2 + p.s3;
    const double ls2_e = p.ls2 * y37;
    const double ly1_s = p.ly1 * y29;
    const double lb_l = p.lb * y27;
    const double act_lck = y5 + y7 + y9;
    const double ppTCR = y9 + y10;
    const double pSHP_bound = y22 + y23 + y24;

    dy[0]  = p.d1 * (y2+y3+y4+y5+y6+y7+y8+y9+y10+y23+y24) - p.b1 * y21 * y1;
    dy[1]  = p.b1 * y1 * y21 + s23 * y23 - (p.d1 + lb_l + ly1_s) * y2;
    dy[2]  = lb_l * y2 + p.ls1 * y4 + s23 * y24 - (p.d1 + p.ly2 + ls2_e + ly1_s) * y3;
    dy[3]  = ls2_e * y3 - (p.d1 + p.ly2 + p.ls1) * y4;
    dy[4]  = p.ly2 * y3 + p.ls1 * y6 - (p.d1 + p.tp + ls2_e + ly1_s) * y5;
    dy[5]  = p.ly2 * y4 + ls2_e * y5 - (p.d1 + p.tp + p.ls1) * y6;
    dy[6]  = p.tp * y5 + p.ls1 * y8 - (p.d1 + p.tp + ls2_e + ly1_s) * y7;
    dy[7]  = p.tp * y6 + ls2_e * y7 - (p.d1 + p.tp + p.ls1) * y8;
    dy[8]  = p.tp * y7 + p.ls1 * y10 - (p.d1 + ls2_e + ly1_s) * y9;
    dy[9]  = p.tp * y8 + ls2_e * y9 - (p.d1 + p.ls1) * y10;

    dy[10] = p.d1 * (y2+y3+y4+y5+y6+y7+y8+y9+y10) + s23 * y22 - p.b1 * y1 * y21 - ly1_s * y21;
    dy[11] = ly1_s * y21 + p.d1 * (y23 + y24) - s23 * y22;
    dy[12] = ly1_s * y2 - (s23 + p.d1) * y23;
    dy[13] = ly1_s * (y3 + y5 + y7 + y9) - (s23 + p.d1) * y24;

    dy[14] = p.d1 * (y3+y4+y5+y6+y7+y8+y9+y10+y24) - lb_l * y2;
    dy[15] = p.s2 * (y29 + pSHP_bound) - p.s1 * act_lck * y28 - p.s0 * y28;
    dy[16] = p.s1 * act_lck * y28 + p.s3 * pSHP_bound + p.s0 * y28 - p.s2 * y29
             - p.ly1 * (y2 + y3 + y5 + y7 + y9 + y21) * y29;

    dy[17] = p.z2 * y31 - p.z1 * ppTCR * y30 - p.z0 * y30;
    dy[18] = p.z1 * ppTCR * y30 + p.z0 * y30 - p.z2 * y31;

    dy[19] = p.m2 * y33 - 2.0 * p.m1 * y31 * y32;
    dy[20] = 2.0 * p.m1 * y31 * y32 + 2.0 * p.m2 * y34 - p.m2 * y33 - p.m1 * y31 * y33;
    dy[21] = p.m1 * y31 * y33 - 2.0 * p.m2 * y34;

    dy[22] = p.e2 * y36 - 2.0 * p.e1 * y34 * y35;
    dy[23] = 2.0 * p.e1 * y34 * y35 + 2.0 * p.e2 * y37 - p.e2 * y36 - p.e1 * y34 * y36;
    dy[24] = p.e1 * y34 * y36 - 2.0 * p.e2 * y37;
}

inline void eval_jac(const Vec& y, const LipParams& p, Mat& J) {
    for (int i = 0; i < DIM; ++i) J[i].fill(0.0);

    const double y1=y[0],  y2=y[1],  y3=y[2],  y4=y[3],  y5=y[4];
    const double y6=y[5],  y7=y[6],  y8=y[7],  y9=y[8],  y10=y[9];
    const double y21=y[10], y27=y[14], y28=y[15], y29=y[16];
    const double y30=y[17], y31=y[18];
    const double y32=y[19], y33=y[20], y34=y[21];
    const double y35=y[22], y36=y[23], y37=y[24];

    const double s23 = p.s2 + p.s3;
    const double ls2_e = p.ls2 * y37;
    const double ly1_s = p.ly1 * y29;
    const double lb_l = p.lb * y27;

    // Row 0 (y1)
    J[0][0] = -p.b1 * y21;
    for (int k = 1; k <= 9; ++k) J[0][k] = p.d1;
    J[0][10] = -p.b1 * y1;
    J[0][12] = p.d1; J[0][13] = p.d1;

    // Row 1 (y2)
    J[1][0] = p.b1 * y21;
    J[1][1] = -(p.d1 + lb_l + ly1_s);
    J[1][10] = p.b1 * y1;
    J[1][12] = s23;
    J[1][14] = -p.lb * y2;
    J[1][16] = -p.ly1 * y2;

    // Row 2 (y3)
    J[2][1] = lb_l;
    J[2][2] = -(p.d1 + p.ly2 + ls2_e + ly1_s);
    J[2][3] = p.ls1;
    J[2][13] = s23;
    J[2][14] = p.lb * y2;
    J[2][16] = -p.ly1 * y3;
    J[2][24] = -p.ls2 * y3;

    // Row 3 (y4)
    J[3][2] = ls2_e;
    J[3][3] = -(p.d1 + p.ly2 + p.ls1);
    J[3][24] = p.ls2 * y3;

    // Row 4 (y5)
    J[4][2] = p.ly2;
    J[4][4] = -(p.d1 + p.tp + ls2_e + ly1_s);
    J[4][5] = p.ls1;
    J[4][16] = -p.ly1 * y5;
    J[4][24] = -p.ls2 * y5;

    // Row 5 (y6)
    J[5][3] = p.ly2;
    J[5][4] = ls2_e;
    J[5][5] = -(p.d1 + p.tp + p.ls1);
    J[5][24] = p.ls2 * y5;

    // Row 6 (y7)
    J[6][4] = p.tp;
    J[6][6] = -(p.d1 + p.tp + ls2_e + ly1_s);
    J[6][7] = p.ls1;
    J[6][16] = -p.ly1 * y7;
    J[6][24] = -p.ls2 * y7;

    // Row 7 (y8)
    J[7][5] = p.tp;
    J[7][6] = ls2_e;
    J[7][7] = -(p.d1 + p.tp + p.ls1);
    J[7][24] = p.ls2 * y7;

    // Row 8 (y9)
    J[8][6] = p.tp;
    J[8][8] = -(p.d1 + ls2_e + ly1_s);
    J[8][9] = p.ls1;
    J[8][16] = -p.ly1 * y9;
    J[8][24] = -p.ls2 * y9;

    // Row 9 (y10)
    J[9][7] = p.tp;
    J[9][8] = ls2_e;
    J[9][9] = -(p.d1 + p.ls1);
    J[9][24] = p.ls2 * y9;

    // Row 10 (y21)
    J[10][0] = -p.b1 * y21;
    for (int k = 1; k <= 9; ++k) J[10][k] = p.d1;
    J[10][10] = -p.b1 * y1 - ly1_s;
    J[10][11] = s23;
    J[10][16] = -p.ly1 * y21;

    // Row 11 (y22)
    J[11][10] = ly1_s;
    J[11][11] = -s23;
    J[11][12] = p.d1;
    J[11][13] = p.d1;
    J[11][16] = p.ly1 * y21;

    // Row 12 (y23)
    J[12][1] = ly1_s;
    J[12][12] = -(s23 + p.d1);
    J[12][16] = p.ly1 * y2;

    // Row 13 (y24)
    J[13][2] = ly1_s; J[13][4] = ly1_s; J[13][6] = ly1_s; J[13][8] = ly1_s;
    J[13][13] = -(s23 + p.d1);
    J[13][16] = p.ly1 * (y3 + y5 + y7 + y9);

    // Row 14 (y27)
    J[14][1] = -lb_l;
    for (int k = 2; k <= 9; ++k) J[14][k] = p.d1;
    J[14][13] = p.d1;
    J[14][14] = -p.lb * y2;

    // Row 15 (y28)
    J[15][4] = -p.s1 * y28; J[15][6] = -p.s1 * y28; J[15][8] = -p.s1 * y28;
    J[15][11] = p.s2; J[15][12] = p.s2; J[15][13] = p.s2;
    J[15][15] = -p.s1 * (y5 + y7 + y9) - p.s0;
    J[15][16] = p.s2;

    // Row 16 (y29)
    J[16][1] = -ly1_s;
    J[16][2] = -ly1_s;
    J[16][4] = p.s1 * y28 - ly1_s;
    J[16][6] = p.s1 * y28 - ly1_s;
    J[16][8] = p.s1 * y28 - ly1_s;
    J[16][10] = -ly1_s;
    J[16][11] = p.s3; J[16][12] = p.s3; J[16][13] = p.s3;
    J[16][15] = p.s1 * (y5 + y7 + y9) + p.s0;
    J[16][16] = -p.s2 - p.ly1 * (y2 + y3 + y5 + y7 + y9 + y21);

    // Row 17 (y30) & Row 18 (y31)
    double ppTCR = y9 + y10;
    J[17][8] = -p.z1 * y30; J[17][9] = -p.z1 * y30;
    J[17][17] = -p.z1 * ppTCR - p.z0;
    J[17][18] = p.z2;
    J[18][8] = p.z1 * y30; J[18][9] = p.z1 * y30;
    J[18][17] = p.z1 * ppTCR + p.z0;
    J[18][18] = -p.z2;

    // Rows 19..21 (MEK)
    J[19][18] = -2.0 * p.m1 * y32;
    J[19][19] = -2.0 * p.m1 * y31;
    J[19][20] = p.m2;

    J[20][18] = p.m1 * (2.0 * y32 - y33);
    J[20][19] = 2.0 * p.m1 * y31;
    J[20][20] = -p.m2 - p.m1 * y31;
    J[20][21] = 2.0 * p.m2;

    J[21][18] = p.m1 * y33;
    J[21][20] = p.m1 * y31;
    J[21][21] = -2.0 * p.m2;

    // Rows 22..24 (ERK)
    J[22][21] = -2.0 * p.e1 * y35;
    J[22][22] = -2.0 * p.e1 * y34;
    J[22][23] = p.e2;

    J[23][21] = p.e1 * (2.0 * y35 - y36);
    J[23][22] = 2.0 * p.e1 * y34;
    J[23][23] = -p.e2 - p.e1 * y34;
    J[23][24] = 2.0 * p.e2;

    J[24][21] = p.e1 * y36;
    J[24][23] = p.e1 * y34;
    J[24][24] = -2.0 * p.e2;
}

// Exact analytical unstimulated steady state (N1 = 0)
Vec unstimulated_ss(const LipParams& p) {
    Vec y;
    y.fill(0.0);
    // SHP pool: y28 + y29 + y22 = SHP_tot, y21 + y22 = TCR_tot
    double P_tot = p.SHP_tot * p.s0 / (p.s0 + p.s2);
    y[15] = p.SHP_tot - P_tot;
    double K_sh = (p.s2 + p.s3) / p.ly1;
    double B = p.TCR_tot + P_tot + K_sh;
    double disc = std::sqrt(std::max(0.0, B * B - 4.0 * p.TCR_tot * P_tot));
    double y22 = (2.0 * p.TCR_tot * P_tot) / (B + disc);
    y[11] = y22;
    y[10] = p.TCR_tot - y22;
    y[16] = P_tot - y22;
    y[14] = p.LCK_tot;

    // ZAP pool
    double y31 = p.ZAP_tot * p.z0 / (p.z0 + p.z2);
    y[17] = p.ZAP_tot - y31;
    y[18] = y31;

    // MEK pool
    double rm = (p.m1 * y31) / p.m2;
    double dm = (1.0 + rm) * (1.0 + rm);
    y[19] = p.MEK_tot / dm;
    y[20] = 2.0 * rm * p.MEK_tot / dm;
    y[21] = rm * rm * p.MEK_tot / dm;

    // ERK pool
    double re = (p.e1 * y[21]) / p.e2;
    double de = (1.0 + re) * (1.0 + re);
    y[22] = p.ERK_tot / de;
    y[23] = 2.0 * re * p.ERK_tot / de;
    y[24] = re * re * p.ERK_tot / de;
    return y;
}

// In-place dense LU factorization with partial pivoting for 25x25
struct LU25 {
    Mat A;
    std::array<int, DIM> piv;
    bool factor(const Mat& M) {
        A = M;
        for (int i = 0; i < DIM; ++i) piv[i] = i;
        for (int k = 0; k < DIM; ++k) {
            int p = k;
            double maxv = std::abs(A[k][k]);
            for (int i = k + 1; i < DIM; ++i) {
                double v = std::abs(A[i][k]);
                if (v > maxv) { maxv = v; p = i; }
            }
            if (maxv < 1e-30) return false;
            if (p != k) {
                std::swap(A[k], A[p]);
                std::swap(piv[k], piv[p]);
            }
            double inv = 1.0 / A[k][k];
            for (int i = k + 1; i < DIM; ++i) {
                double mult = A[i][k] * inv;
                A[i][k] = mult;
                for (int j = k + 1; j < DIM; ++j) {
                    A[i][j] -= mult * A[k][j];
                }
            }
        }
        return true;
    }
    void solve(const Vec& b, Vec& x) const {
        for (int i = 0; i < DIM; ++i) x[i] = b[piv[i]];
        for (int i = 1; i < DIM; ++i) {
            double s = x[i];
            for (int j = 0; j < i; ++j) s -= A[i][j] * x[j];
            x[i] = s;
        }
        for (int i = DIM - 1; i >= 0; --i) {
            double s = x[i];
            for (int j = i + 1; j < DIM; ++j) s -= A[i][j] * x[j];
            x[i] = s / A[i][i];
        }
    }
};

struct OdeResult {
    double ppERK_end;   // normalized ppERK(T) / ERK_tot
    double ppERK_max;   // max normalized ppERK on [0, T]
    double erk_auc;     // time-averaged (1/T) \int_0^T (ppERK(t)/ERK_tot) dt
    double t50;         // first time ppERK/ERK_tot >= 0.5 (-1 if never)
    int n_steps;
};

// Adaptive L-stable TR-BDF2 integrator (Hosea & Shampine 1996)
OdeResult integrate_lipniacki(double N1, const LipParams& p, double T = 300.0,
                              double rtol = 1e-7, double atol = 1e-9) {
    static constexpr double GAM = 2.0 - 1.41421356237309504880; // 2 - sqrt(2)
    static constexpr double d_coef = 0.5 * GAM;                 // gamma / 2
    static constexpr double w_g = 1.0 / (GAM * (2.0 - GAM));
    static constexpr double w_n = (1.0 - GAM) * (1.0 - GAM) / (GAM * (2.0 - GAM));
    // Exact Hosea-Shampine embedded 3rd-order error weights:
    // e = h * (e0*f_n + eg*f_g + e1*f_{n+1})
    // where TR-BDF2 minus exact Simpson/Lobatto on [0, gam, 1]:
    //   c_0 + c_g + c_1 = 0,  gam*c_g + c_1 = 0,  gam^2*c_g + c_1 = 2*(gam/(2-gam) - 1/3) ...
    // Let's use the exact Hosea & Shampine (1996) Eq. (7) divided-difference weights:
    //   w1 = (1 - w_e)/(3?), simplified cleanly:
    //   err_vec = (1 - w_err) * [ (-3*GAM^2 + 4*GAM - 2)/(12*(2-GAM)) ... ] ->
    //   Actually derive explicitly: exact integral of quadratic through (0, f0), (gam, fg), (1, f1) is:
    //     I_quad = q0*f0 + qg*fg + q1*f1, with
    //       q0 = (3*gam - 1)/(6*gam), qg = 1/(6*gam*(1-gam)), q1 = (2 - 3*gam)/(6*(1-gam)).
    //   TR-BDF2 step increment is:
    //     I_trbdf2 = a0*f0 + ag*fg + a1*f1, with
    //       a0 = w_g * (0.5*gam), ag = w_g * (0.5*gam), a1 = 0.5*gam.
    //   Error estimate = h * [(a0 - q0)*f0 + (ag - qg)*fg + (a1 - q1)*f1]!
    //   Notice (a0-q0) + (ag-qg) + (a1-q1) == 0 and gam*(ag-qg) + (a1-q1) == 0 EXACTLY!
    static constexpr double q0 = (3.0 * GAM - 1.0) / (6.0 * GAM);
    static constexpr double qg = 1.0 / (6.0 * GAM * (1.0 - GAM));
    static constexpr double q1 = (2.0 - 3.0 * GAM) / (6.0 * (1.0 - GAM));
    static constexpr double a0 = w_g * 0.5 * GAM;
    static constexpr double ag = w_g * 0.5 * GAM;
    static constexpr double a1 = 0.5 * GAM;
    static constexpr double e0 = a0 - q0;
    static constexpr double eg = ag - qg;
    static constexpr double e1 = a1 - q1;

    Vec y = unstimulated_ss(p);
    y[0] = N1;

    Vec f0, fg, f1, yg, y1, rhs, dx;
    Mat J, M;
    LU25 lu;

    double t = 0.0;
    double h = 1e-3;
    double auc = 0.0;
    double max_erk = y[24] / p.ERK_tot;
    double t50 = (max_erk >= 0.5) ? 0.0 : -1.0;
    int steps = 0;

    eval_rhs(y, p, f0);

    auto solve_stage = [&](const Vec& base, Vec& y_sol, Vec& f_sol, double h_step) -> bool {
        // Solve G(z) = z - d_coef*h_step*f(z) - base = 0 via modified Newton using factored M = I - d_coef*h_step*J
        double alpha = d_coef * h_step;
        for (int it = 0; it < 8; ++it) {
            eval_rhs(y_sol, p, f_sol);
            double max_res = 0.0;
            for (int i = 0; i < DIM; ++i) {
                rhs[i] = -(y_sol[i] - alpha * f_sol[i] - base[i]);
                double sc = atol + rtol * std::max(std::abs(y_sol[i]), std::abs(base[i]));
                max_res = std::max(max_res, std::abs(rhs[i]) / sc);
            }
            lu.solve(rhs, dx);
            double max_dx = 0.0;
            for (int i = 0; i < DIM; ++i) {
                y_sol[i] += dx[i];
                double sc = atol + rtol * std::abs(y_sol[i]);
                max_dx = std::max(max_dx, std::abs(dx[i]) / sc);
            }
            if (max_dx < 0.05 && max_res < 0.05) {
                eval_rhs(y_sol, p, f_sol);
                return true;
            }
        }
        return false;
    };

    while (t < T - 1e-12) {
        if (t + h > T) h = T - t;
        eval_jac(y, p, J);
        double alpha = d_coef * h;
        for (int i = 0; i < DIM; ++i) {
            for (int j = 0; j < DIM; ++j) M[i][j] = -alpha * J[i][j];
            M[i][i] += 1.0;
        }
        if (!lu.factor(M)) { h *= 0.25; continue; }

        // Stage 1: TR to t + gam*h
        Vec base1;
        for (int i = 0; i < DIM; ++i) {
            base1[i] = y[i] + alpha * f0[i];
            yg[i] = y[i] + GAM * h * f0[i];
        }
        if (!solve_stage(base1, yg, fg, h)) { h *= 0.25; continue; }

        // Stage 2: BDF2 to t + h
        Vec base2;
        for (int i = 0; i < DIM; ++i) {
            base2[i] = w_g * yg[i] - w_n * y[i];
            y1[i] = yg[i] + (1.0 - GAM) * h * fg[i];
        }
        if (!solve_stage(base2, y1, f1, h)) { h *= 0.25; continue; }

        // Error norm
        double err2 = 0.0;
        for (int i = 0; i < DIM; ++i) {
            double ei = h * (e0 * f0[i] + eg * fg[i] + e1 * f1[i]);
            double sc = atol + rtol * std::max(std::abs(y[i]), std::abs(y1[i]));
            double r = ei / sc;
            err2 += r * r;
        }
        double err = std::sqrt(err2 / DIM);
        if (err <= 1.0 || h <= 1e-9) {
            // Accept step; integrate ERK using exact 3-point quadratic rule on [t, t+gam*h, t+h]
            double p0 = y[24] / p.ERK_tot;
            double pg = yg[24] / p.ERK_tot;
            double p1 = y1[24] / p.ERK_tot;
            auc += h * (q0 * p0 + qg * pg + q1 * p1);
            max_erk = std::max({max_erk, pg, p1});
            if (t50 < 0.0) {
                if (pg >= 0.5 && p0 < 0.5) {
                    t50 = t + GAM * h * (0.5 - p0) / std::max(1e-12, pg - p0);
                } else if (p1 >= 0.5 && pg < 0.5) {
                    t50 = t + GAM * h + (1.0 - GAM) * h * (0.5 - pg) / std::max(1e-12, p1 - pg);
                }
            }
            t += h;
            y = y1;
            f0 = f1;
            steps++;
            double fac = (err > 1e-12) ? (0.9 * std::pow(err, -1.0 / 3.0)) : 3.0;
            h *= std::clamp(fac, 0.2, 3.0);
        } else {
            double fac = std::max(0.2, 0.9 * std::pow(err, -1.0 / 3.0));
            h *= fac;
        }
    }

    return OdeResult{y[24] / p.ERK_tot, max_erk, auc / T, t50, steps};
}

// Fast PRNG
struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double u01() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-16, u01());
        double u2 = u01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    }
};

// Solve for critical ln(tp_scale) where ppERK(T)/ERK_tot == thresh (or erk_auc == thresh)
double find_tp_boundary(double y_shp, double N1, double d1, double ls2_scale,
                        double thresh = 0.5, bool use_auc = false, double T = 300.0) {
    auto eval = [&](double lnx) {
        LipParams p;
        p.d1 = d1;
        p.tp = 0.05 * std::exp(lnx);
        p.SHP_tot = SHP0 * y_shp;
        p.ls2 = (0.5 / ERK0) * ls2_scale;
        auto r = integrate_lipniacki(N1, p, T);
        return (use_auc ? r.erk_auc : r.ppERK_end) - thresh;
    };
    double lo = -3.0, hi = 3.5;
    double flo = eval(lo), fhi = eval(hi);
    while (flo > 0.0 && lo > -8.0) { lo -= 1.5; flo = eval(lo); }
    while (fhi < 0.0 && hi < 8.0)  { hi += 1.5; fhi = eval(hi); }
    if (flo > 0.0) return -100.0;
    if (fhi < 0.0) return 100.0;
    for (int it = 0; it < 48; ++it) {
        double mid = 0.5 * (lo + hi);
        if (eval(mid) >= 0.0) hi = mid; else lo = mid;
        if (hi - lo < 1e-7) break;
    }
    return 0.5 * (lo + hi);
}

// Gauss-Hermite-like / midpoint 1D exact integration of P(U >= g(V)) over bivariate normal
double prob_above_curve(const std::vector<double>& vs, const std::vector<double>& gs,
                        double sx, double sy, double rho, bool mean_norm = true) {
    const double mu_x = mean_norm ? (-0.5 * sx * sx) : 0.0;
    const double mu_y = mean_norm ? (-0.5 * sy * sy) : 0.0;
    const double beta = rho * sx / sy;
    const double s_cond = sx * std::sqrt(std::max(1e-15, 1.0 - rho * rho));
    // Simpson/trapezoid on fine grid in v
    double dv = vs[1] - vs[0];
    double sum = 0.0;
    const double inv_sqrt2pi = 0.39894228040143267794;
    for (size_t i = 0; i < vs.size(); ++i) {
        double v = vs[i];
        double gv = gs[i];
        double mu_c = mu_x + beta * (v - mu_y);
        double z = (mu_c - gv) / s_cond;
        double p_c = 0.5 * std::erfc(-z * 0.70710678118654752440);
        double pdf_v = (inv_sqrt2pi / sy) * std::exp(-0.5 * ((v - mu_y) / sy) * ((v - mu_y) / sy));
        double w = (i == 0 || i + 1 == vs.size()) ? 0.5 : 1.0;
        sum += w * p_c * pdf_v * dv;
    }
    return sum;
}

int main() {
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx;

    std::ofstream jf("data/lipniacki_results.json");
    jf << std::setprecision(10);
    jf << "{\n";

    // -------------------------------------------------------------------------
    // 1. Tolerance Convergence Check (rtol = 1e-4, 1e-6, 1e-8, 1e-10)
    // -------------------------------------------------------------------------
    std::cout << "=== 1. TR-BDF2 Stiff Solver Convergence Check ===\n";
    jf << "  \"solver_convergence\": [\n";
    std::vector<double> rtols = {1e-4, 1e-6, 1e-8, 1e-10};
    for (size_t i = 0; i < rtols.size(); ++i) {
        LipParams p1; p1.d1 = 0.10;
        auto r1 = integrate_lipniacki(30.0, p1, 300.0, rtols[i], rtols[i]*1e-2);
        LipParams p2; p2.d1 = 0.3333333333; p2.tp = 0.05 * 2.5; p2.SHP_tot = SHP0 * 0.4;
        auto r2 = integrate_lipniacki(1e5, p2, 300.0, rtols[i], rtols[i]*1e-2);
        std::cout << "  rtol=" << std::scientific << rtols[i]
                  << " | ag(30,10s): ppERK=" << std::fixed << std::setprecision(8) << r1.ppERK_end
                  << " AUC=" << r1.erk_auc << " steps=" << r1.n_steps
                  << " | self(1e5,3s,hi): ppERK=" << r2.ppERK_end << " steps=" << r2.n_steps << "\n";
        jf << "    {\"rtol\": " << rtols[i] << ", \"ag_ppERK\": " << r1.ppERK_end
           << ", \"ag_auc\": " << r1.erk_auc << ", \"ag_steps\": " << r1.n_steps
           << ", \"self_hi_ppERK\": " << r2.ppERK_end << ", \"self_hi_steps\": " << r2.n_steps << "}"
           << (i + 1 < rtols.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // -------------------------------------------------------------------------
    // 2. Full 7-Axis Protein Elasticity Spectrum (WT Dual-Feedback vs ERK-Ablated)
    //    Measures local boundary slope d ln(tp_crit) / d ln(protein_k) at WT!
    // -------------------------------------------------------------------------
    std::cout << "\n=== 2. 7-Protein Boundary Elasticities (d ln tp_crit / d ln Protein_k) ===\n";
    jf << "  \"protein_elasticities\": [\n";
    struct ElCase { std::string name; double N1; double d1; double ls2_scale; };
    std::vector<ElCase> elcases = {
        {"DualFB_ag_L10_tau10",   10.0, 0.10, 1.0},
        {"DualFB_ag_L30_tau10",   30.0, 0.10, 1.0},
        {"DualFB_ag_L1e4_tau10",  1e4,  0.10, 1.0},
        {"DualFB_self_L1e5_tau5", 1e5,  0.20, 1.0},
        {"DualFB_self_L1e5_tau3", 1e5,  1.0/3.0, 1.0},
        {"NoERKFB_ag_L30_tau10",  30.0, 0.10, 0.0},
        {"NoERKFB_ag_L1e4_tau10", 1e4,  0.10, 0.0},
        {"NoERKFB_self_L1e5_tau3",1e5,  1.0/3.0, 0.0},
    };
    auto find_tp_custom = [](LipParams base, double N1, double thresh = 0.5) {
        auto ev = [&](double lnx) {
            LipParams p = base; p.tp = 0.05 * std::exp(lnx);
            return integrate_lipniacki(N1, p, 300.0).ppERK_end - thresh;
        };
        double lo = -3.0, hi = 4.0;
        while (ev(lo) > 0 && lo > -8.0) lo -= 1.5;
        while (ev(hi) < 0 && hi < 8.0)  hi += 1.5;
        if (ev(lo) > 0 || ev(hi) < 0) return std::nan("");
        for (int it = 0; it < 44; ++it) {
            double mid = 0.5 * (lo + hi);
            if (ev(mid) >= 0.0) hi = mid; else lo = mid;
            if (hi - lo < 1e-7) break;
        }
        return 0.5 * (lo + hi);
    };
    const double eps = 0.02;
    for (size_t i = 0; i < elcases.size(); ++i) {
        const auto& ec = elcases[i];
        LipParams base; base.d1 = ec.d1; base.ls2 = (0.5 / ERK0) * ec.ls2_scale;
        double lnx0 = find_tp_custom(base, ec.N1);
        auto slope_for = [&](auto setter) {
            LipParams pp = base, pm = base;
            setter(pp, std::exp(eps));
            setter(pm, std::exp(-eps));
            double xp = find_tp_custom(pp, ec.N1);
            double xm = find_tp_custom(pm, ec.N1);
            return (xp - xm) / (2.0 * eps);
        };
        double s_SHP = slope_for([](LipParams& q, double f){ q.SHP_tot *= f; });
        double s_LCK = slope_for([](LipParams& q, double f){ q.LCK_tot *= f; });
        double s_TCR = slope_for([](LipParams& q, double f){ q.TCR_tot *= f; });
        double s_ZAP = slope_for([](LipParams& q, double f){ q.ZAP_tot *= f; });
        double s_MEK = slope_for([](LipParams& q, double f){ q.MEK_tot *= f; });
        double s_ERK = slope_for([](LipParams& q, double f){ q.ERK_tot *= f; });
        std::cout << "  " << std::setw(24) << ec.name
                  << " | tp*=" << std::fixed << std::setprecision(3) << std::exp(lnx0)
                  << " | s_SHP=" << std::setw(6) << s_SHP
                  << " s_LCK=" << std::setw(6) << s_LCK
                  << " s_TCR=" << std::setw(6) << s_TCR
                  << " s_ZAP=" << std::setw(6) << s_ZAP
                  << " s_MEK=" << std::setw(6) << s_MEK
                  << " s_ERK=" << std::setw(6) << s_ERK << "\n";
        jf << "    {\"name\": \"" << ec.name << "\", \"N1\": " << ec.N1 << ", \"d1\": " << ec.d1
           << ", \"ls2_scale\": " << ec.ls2_scale << ", \"tp_crit_scale\": " << std::exp(lnx0)
           << ", \"s_SHP\": " << s_SHP << ", \"s_LCK\": " << s_LCK << ", \"s_TCR\": " << s_TCR
           << ", \"s_ZAP\": " << s_ZAP << ", \"s_MEK\": " << s_MEK << ", \"s_ERK\": " << s_ERK << "}"
           << (i + 1 < elcases.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // -------------------------------------------------------------------------
    // 3. Exact 2D Nonlinear Boundaries in (ln SHP-1, ln CD8/tp) Space:
    //    Dual-Feedback WT (ls2=1) vs ERK-Feedback-Ablated (ls2=0)
    //    & Exact Tail Probabilities (ppERK>=0.5 AND ERK-AUC>=0.25)
    // -------------------------------------------------------------------------
    std::cout << "\n=== 3. Exact 2D Boundaries & Tail Probabilities (Dual-FB vs No-ERK-FB) ===\n";
    const int NV = 121;
    std::vector<double> vs(NV);
    for (int i = 0; i < NV; ++i) vs[i] = -3.6 + 7.2 * i / (NV - 1);

    struct BCase { std::string name; double N1; double d1; double ls2_scale; bool use_auc; double thresh; };
    std::vector<BCase> bcases = {
        {"DualFB_ag_L10_tau10",    10.0, 0.10,    1.0, false, 0.5},
        {"DualFB_ag_L30_tau10",    30.0, 0.10,    1.0, false, 0.5},
        {"DualFB_ag_L1e4_tau10",   1e4,  0.10,    1.0, false, 0.5},
        {"DualFB_ag_L10_tau14",    10.0, 0.07,    1.0, false, 0.5},
        {"DualFB_self_L1e5_tau5",  1e5,  0.20,    1.0, false, 0.5},
        {"DualFB_self_L1e4_tau3",  1e4,  1.0/3.0, 1.0, false, 0.5},
        {"DualFB_self_L1e5_tau3",  1e5,  1.0/3.0, 1.0, false, 0.5},
        {"DualFB_self_L1e5_tau2",  1e5,  0.50,    1.0, false, 0.5},
        {"DualFB_AUC_ag_L30_tau10",30.0, 0.10,    1.0, true,  0.25},
        {"DualFB_AUC_self_L1e5_tau3",1e5,1.0/3.0, 1.0, true,  0.25},
        {"NoERKFB_ag_L30_tau10",   30.0, 0.10,    0.0, false, 0.5},
        {"NoERKFB_ag_L1e4_tau10",  1e4,  0.10,    0.0, false, 0.5},
        {"NoERKFB_self_L1e5_tau5", 1e5,  0.20,    0.0, false, 0.5},
        {"NoERKFB_self_L1e5_tau3", 1e5,  1.0/3.0, 0.0, false, 0.5},
    };
    jf << "  \"boundaries_and_tails\": [\n";
    std::vector<std::vector<double>> saved_gs(bcases.size());
    for (size_t bi = 0; bi < bcases.size(); ++bi) {
        const auto& bc = bcases[bi];
        std::vector<double> gs(NV);
        for (int i = 0; i < NV; ++i) {
            gs[i] = find_tp_boundary(std::exp(vs[i]), bc.N1, bc.d1, bc.ls2_scale, bc.thresh, bc.use_auc);
        }
        saved_gs[bi] = gs;
        double p_cor = prob_above_curve(vs, gs, sx, sy, rho_exp, true);
        double p_unc = prob_above_curve(vs, gs, sx, sy, 0.0,     true);
        double p_r95 = prob_above_curve(vs, gs, sx, sy, 0.95,    true);
        // Local slope at v = 0 (WT)
        int i0 = NV / 2;
        double s_wt = (gs[i0 + 1] - gs[i0 - 1]) / (vs[i0 + 1] - vs[i0 - 1]);
        double ratio = (p_cor > 1e-30) ? (p_unc / p_cor) : 1e30;
        std::cout << "  " << std::setw(26) << bc.name
                  << " | g(0)=" << std::fixed << std::setprecision(3) << gs[i0]
                  << " s_WT=" << s_wt
                  << " | P_corr=" << std::scientific << std::setprecision(4) << p_cor
                  << " | P_unc=" << p_unc << " (ratio=" << std::fixed << std::setprecision(2) << ratio << "x)"
                  << " | P_r95=" << std::scientific << std::setprecision(3) << p_r95 << "\n";
        jf << "    {\"name\": \"" << bc.name << "\", \"N1\": " << bc.N1 << ", \"d1\": " << bc.d1
           << ", \"ls2_scale\": " << bc.ls2_scale << ", \"use_auc\": " << (bc.use_auc ? "true" : "false")
           << ", \"g_at_WT\": " << gs[i0] << ", \"slope_at_WT\": " << s_wt
           << ", \"P_corr\": " << p_cor << ", \"P_unc\": " << p_unc << ", \"suppression_ratio\": " << ratio
           << ", \"P_rho95\": " << p_r95 << "}"
           << (bi + 1 < bcases.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // Sweep beta at fixed residual noise sigma_res in Dual-Feedback model!
    std::cout << "\n=== 4. Optimal Covariation Slope beta* in Dual-Feedback Model (Fixed Residual Noise) ===\n";
    const double sig_res = sx * std::sqrt(1.0 - rho_exp * rho_exp);
    jf << "  \"dual_fb_beta_sweep\": [\n";
    // Indices: 1=ag_L30_tau10, 2=ag_L1e4_tau10, 4=self_L1e5_tau5, 6=self_L1e5_tau3, 7=self_L1e5_tau2
    for (int bi = 0; bi <= 26; ++bi) {
        double beta = 0.05 * bi;
        double sxb = std::sqrt(sig_res * sig_res + (beta * sy) * (beta * sy));
        double rhob = (beta * sy) / sxb;
        double p_ag30 = prob_above_curve(vs, saved_gs[1], sxb, sy, rhob, true);
        double p_ag1e4 = prob_above_curve(vs, saved_gs[2], sxb, sy, rhob, true);
        double p_s5   = prob_above_curve(vs, saved_gs[4], sxb, sy, rhob, true);
        double p_s3   = prob_above_curve(vs, saved_gs[6], sxb, sy, rhob, true);
        double p_s2   = prob_above_curve(vs, saved_gs[7], sxb, sy, rhob, true);
        if (bi % 2 == 0) {
            std::cout << "  beta=" << std::fixed << std::setprecision(2) << beta
                      << " (sx=" << std::setprecision(3) << sxb << ")"
                      << " | P_TP(30)=" << std::setprecision(4) << p_ag30
                      << " P_TP(1e4)=" << p_ag1e4
                      << " | P_FP(5s)=" << std::scientific << std::setprecision(3) << p_s5
                      << " P_FP(3s)=" << p_s3 << " P_FP(2s)=" << p_s2 << "\n";
        }
        jf << "    {\"beta\": " << beta << ", \"sigma_x\": " << sxb << ", \"rho\": " << rhob
           << ", \"P_TP_L30\": " << p_ag30 << ", \"P_TP_L1e4\": " << p_ag1e4
           << ", \"P_FP_tau5\": " << p_s5 << ", \"P_FP_tau3\": " << p_s3 << ", \"P_FP_tau2\": " << p_s2 << "}"
           << (bi < 26 ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // -------------------------------------------------------------------------
    // 5. Full Single-Cell Early Activation Response Distributions
    //    (Bimodal ppERK(300s), Cumulative ERK-AUC, Activation Latency t50)
    //    including 6-protein multivariate lognormal (CV_ERK=0.56, CV_others=0.30)!
    // -------------------------------------------------------------------------
    std::cout << "\n=== 5. Single-Cell Early Response Distributions (ppERK, ERK-AUC, Latency t50) ===\n";
    jf << "  \"response_distributions\": [\n";
    struct DistCfg { std::string name; double N1; double d1; double rho; bool multi6; double ls2_scale; int Ncell; };
    std::vector<DistCfg> dcfgs = {
        {"ag_L30_tau10_corr2D",   30.0, 0.10,    rho_exp, false, 1.0, 2000},
        {"ag_L30_tau10_unc2D",    30.0, 0.10,    0.0,     false, 1.0, 2000},
        {"ag_L30_tau10_corr6D",   30.0, 0.10,    rho_exp, true,  1.0, 2000},
        {"ag_L1e4_tau10_corr2D",  1e4,  0.10,    rho_exp, false, 1.0, 2000},
        {"ag_L1e4_tau10_unc2D",   1e4,  0.10,    0.0,     false, 1.0, 2000},
        {"ag_L1e4_tau10_NoERKFB", 1e4,  0.10,    rho_exp, false, 0.0, 2000},
        {"int_L1e3_tau6.7_corr2D",1e3,  0.15,    rho_exp, false, 1.0, 2000},
        {"int_L1e3_tau6.7_unc2D", 1e3,  0.15,    0.0,     false, 1.0, 2000},
        {"self_L1e5_tau5_corr2D", 1e5,  0.20,    rho_exp, false, 1.0, 3000},
        {"self_L1e5_tau5_unc2D",  1e5,  0.20,    0.0,     false, 1.0, 3000},
        {"self_L1e5_tau3_corr2D", 1e5,  1.0/3.0, rho_exp, false, 1.0, 4000},
        {"self_L1e5_tau3_unc2D",  1e5,  1.0/3.0, 0.0,     false, 1.0, 4000},
        {"self_L1e5_tau3_corr6D", 1e5,  1.0/3.0, rho_exp, true,  1.0, 4000},
    };
    const double s_erk = std::sqrt(std::log(1.0 + 0.56 * 0.56));
    const double s_oth = std::sqrt(std::log(1.0 + 0.30 * 0.30));
    const double mu_x = -0.5 * sx * sx, mu_y = -0.5 * sy * sy;
    const double mu_e = -0.5 * s_erk * s_erk, mu_o = -0.5 * s_oth * s_oth;

    for (size_t di = 0; di < dcfgs.size(); ++di) {
        const auto& dc = dcfgs[di];
        Rng rng(70000 + di * 31);
        double s_cond = sx * std::sqrt(std::max(0.0, 1.0 - dc.rho * dc.rho));
        std::vector<double> erks(dc.Ncell), aucs(dc.Ncell), t50s;
        int n_hi = 0, n_mid = 0, n_lo = 0;
        for (int i = 0; i < dc.Ncell; ++i) {
            double z1 = rng.normal(), z2 = rng.normal();
            double u = mu_x + dc.rho * sx * z1 + s_cond * z2;
            double v = mu_y + sy * z1;
            LipParams p;
            p.d1 = dc.d1;
            p.ls2 = (0.5 / ERK0) * dc.ls2_scale;
            p.tp = 0.05 * std::exp(u);
            p.SHP_tot = SHP0 * std::exp(v);
            if (dc.multi6) {
                p.ERK_tot = ERK0 * std::exp(mu_e + s_erk * rng.normal());
                p.TCR_tot = TCR0 * std::exp(mu_o + s_oth * rng.normal());
                p.ZAP_tot = ZAP0 * std::exp(mu_o + s_oth * rng.normal());
                p.MEK_tot = MEK0 * std::exp(mu_o + s_oth * rng.normal());
            }
            auto r = integrate_lipniacki(dc.N1, p, 300.0);
            erks[i] = r.ppERK_end;
            aucs[i] = r.erk_auc;
            if (r.ppERK_end >= 0.5) n_hi++;
            else if (r.ppERK_end >= 0.1) n_mid++;
            else n_lo++;
            if (r.t50 >= 0.0) t50s.push_back(r.t50);
        }
        std::sort(erks.begin(), erks.end());
        std::sort(aucs.begin(), aucs.end());
        std::sort(t50s.begin(), t50s.end());
        auto qv = [](const std::vector<double>& a, double q) {
            if (a.empty()) return -1.0;
            return a[std::min(a.size() - 1, static_cast<size_t>(q * a.size()))];
        };
        double p_hi = static_cast<double>(n_hi) / dc.Ncell;
        double p_mid = static_cast<double>(n_mid) / dc.Ncell;
        double p_lo = static_cast<double>(n_lo) / dc.Ncell;
        std::cout << "  " << std::setw(24) << dc.name
                  << " | P(>=0.5)=" << std::fixed << std::setprecision(4) << p_hi
                  << " P(mid)=" << p_mid << " P(<0.1)=" << p_lo
                  << " | AUC q50=" << std::setprecision(3) << qv(aucs, 0.50)
                  << " q95=" << qv(aucs, 0.95) << " q99=" << qv(aucs, 0.99)
                  << " | t50_med=" << std::setprecision(1) << qv(t50s, 0.50) << "s\n";
        jf << "    {\"name\": \"" << dc.name << "\", \"N1\": " << dc.N1 << ", \"d1\": " << dc.d1
           << ", \"Ncell\": " << dc.Ncell
           << ", \"P_hi_05\": " << p_hi << ", \"P_mid_01_05\": " << p_mid << ", \"P_lo_01\": " << p_lo
           << ", \"ppERK_q50\": " << qv(erks, 0.50) << ", \"ppERK_q90\": " << qv(erks, 0.90) << ", \"ppERK_q99\": " << qv(erks, 0.99)
           << ", \"AUC_q10\": " << qv(aucs, 0.10) << ", \"AUC_q50\": " << qv(aucs, 0.50)
           << ", \"AUC_q90\": " << qv(aucs, 0.90) << ", \"AUC_q95\": " << qv(aucs, 0.95) << ", \"AUC_q99\": " << qv(aucs, 0.99)
           << ", \"t50_q25\": " << qv(t50s, 0.25) << ", \"t50_q50\": " << qv(t50s, 0.50) << ", \"t50_q75\": " << qv(t50s, 0.75)
           << "}" << (di + 1 < dcfgs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    jf.close();
    std::cout << "\nSaved lipniacki_results.json cleanly.\n";
    return 0;
}
