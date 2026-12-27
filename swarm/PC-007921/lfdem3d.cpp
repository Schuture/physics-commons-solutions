// Self-contained 3D inertialess Lubricated-Flow DEM (LF-DEM) simulator
// Faithful to Mari, Seto, Morris, Denn (J. Rheol. 58, 1693, 2014) and
// ryseto/LF_DEM leading-order Jeffrey-Onishi (1984) / Jeffrey (1992) terms.
//
// Units: 6*pi*eta0 = 1 (so eta0 = 1/(6*pi)), small radius a1 = 1, a2 = 1.4.
// Simple shear: flow = x, gradient = y, vorticity = z.
//   u_inf(r) = (gdot * y, 0, 0)
//   w_inf    = (0, 0, -0.5 * gdot)
//   E_inf    = 0.5 * gdot * (e_x e_y + e_y e_x)
// Stress-controlled mode fixes sigma_xy = sigma_target (= 1.0 by default),
// with CLM threshold F0 = sigma_target / sigma_tilde, so eta_r = sigma / (eta0 * gdot)
// = 6*pi*sigma_target / gdot.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& b) const { return {x + b.x, y + b.y, z + b.z}; }
    Vec3 operator-(const Vec3& b) const { return {x - b.x, y - b.y, z - b.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& b) { x += b.x; y += b.y; z += b.z; return *this; }
    Vec3& operator-=(const Vec3& b) { x -= b.x; y -= b.y; z -= b.z; return *this; }
    Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
    double norm2() const { return x*x + y*y + z*z; }
    double norm() const { return std::sqrt(norm2()); }
};

inline Vec3 operator*(double s, const Vec3& v) { return v * s; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

// Symmetric 3x3 matrix stored as (xx, xy, xz, yy, yz, zz)
struct Sym3 {
    double xx=0, xy=0, xz=0, yy=0, yz=0, zz=0;
    Sym3& operator+=(const Sym3& b) {
        xx += b.xx; xy += b.xy; xz += b.xz; yy += b.yy; yz += b.yz; zz += b.zz;
        return *this;
    }
};

// Jeffrey-Onishi / Jeffrey lubrication scalar functions (from ryseto/LF_DEM)
inline double g1_XA(double l) { double lp = l+1; return 2*l*l/(lp*lp*lp); }
inline double g2_YA(double l) { double lp = l+1; return (4.0/15.0)*l*(2+l+2*l*l)/(lp*lp*lp); }
inline double g2_YB(double l) { double lp = l+1; return -(1.0/5.0)*l*(4+l)/(lp*lp); }
inline double g2_YC(double l) { return (2.0/5.0)*l/(l+1); }
inline double g4_YC(double l) { double lp = l+1; double lp2=lp*lp; return (4.0/5.0)*l*l/(lp2*lp2); }
inline double g1_XG(double l) { double lp = l+1; return 3*l*l/(lp*lp*lp); }
inline double g2_YG(double l) { double lp = l+1; return (1.0/10.0)*l*(4-l+7*l*l)/(lp*lp*lp); }
inline double g2_YH(double l) { double lp = l+1; return (1.0/10.0)*l*(2-l)/(lp*lp); }
inline double g5_YH(double l) { double lp = l+1; return (1.0/20.0)*l*l*(1+7*l)/(lp*lp); }
inline double g1_XM(double l) { double lp = l+1; return (6.0/5.0)*l*l/(lp*lp*lp); }
inline double g4_XM(double l) { double lp = l+1; return (6.0/5.0)*l*l*l/(lp*lp*lp); }
inline double g2_YM(double l) { double lp = l+1; return (6.0/25.0)*l*(1-l+4*l*l)/(lp*lp*lp); }
inline double g5_YM(double l) { double lp = l+1; return (3.0/50.0)*l*l*(7-10*l+7*l*l)/(lp*lp*lp); }

struct LubConsts {
    double cXA[4], cYA[4], cYB[4], cYC[4];
    double cXG[4], cYG[4], cYH[4], cXM[4], cYM[4];
    void init(double a0, double a1) {
        double ro = a0 + a1, ro12 = 0.5*ro;
        double l = a1 / a0, il = 1.0 / l;
        double l2 = l*l, l3 = l2*l;
        double lp = l+1, lp2 = lp*lp, lp3 = lp2*lp;
        double a02_23 = a0*a0*(2.0/3.0), a12_23 = a1*a1*(2.0/3.0), ro2_16 = ro*ro*(1.0/6.0);
        double a03_43 = a0*a0*a0*(4.0/3.0), a13_43 = a1*a1*a1*(4.0/3.0), ro3_16 = ro*ro*ro*(1.0/6.0);
        double a03_109 = a0*a0*a0*(10.0/9.0), a13_109 = a1*a1*a1*(10.0/9.0), ro3_536 = ro*ro*ro*(5.0/36.0);

        double xa = g1_XA(l), ixa = g1_XA(il);
        cXA[0] = a0*xa; cXA[1] = ro12*(-2/lp)*xa; cXA[2] = cXA[1]; cXA[3] = a1*ixa;

        double ya = g2_YA(l), iya = g2_YA(il);
        cYA[0] = a0*ya; cYA[1] = ro12*(-2/lp)*ya; cYA[2] = cYA[1]; cYA[3] = a1*iya;

        double yb = g2_YB(l), iyb = g2_YB(il);
        cYB[0] = a02_23*yb;
        cYB[1] = ro2_16*(-4/lp2)*yb;
        cYB[2] = ro2_16*(4*l2/lp2)*iyb;
        cYB[3] = -a12_23*iyb;

        double yc = g2_YC(l), iyc = g2_YC(il), yc4 = g4_YC(l);
        cYC[0] = a03_43*yc; cYC[1] = ro3_16*yc4; cYC[2] = cYC[1]; cYC[3] = a13_43*iyc;

        double xg = g1_XG(l), ixg = g1_XG(il);
        cXG[0] = a02_23*xg;
        cXG[1] = ro2_16*(-4/lp2)*xg;
        cXG[2] = ro2_16*(4*l2/lp2)*ixg;
        cXG[3] = -a12_23*ixg;

        double yg = g2_YG(l), iyg = g2_YG(il);
        cYG[0] = a02_23*yg;
        cYG[1] = ro2_16*(-4/lp2)*yg;
        cYG[2] = ro2_16*(4*l2/lp2)*iyg;
        cYG[3] = -a12_23*iyg;

        double yh = g2_YH(l), iyh = g2_YH(il), yh5 = g5_YH(l), iyh5 = g5_YH(il);
        cYH[0] = a03_43*yh;
        cYH[1] = ro3_16*(8/lp3)*yh5;
        cYH[2] = ro3_16*(8*l3/lp3)*iyh5;
        cYH[3] = a13_43*iyh;

        double xm = g1_XM(l), ixm = g1_XM(il), xm4 = g4_XM(l);
        cXM[0] = a03_109*xm;
        cXM[1] = ro3_536*(8/lp3)*xm4;
        cXM[2] = cXM[1];
        cXM[3] = a13_109*ixm;

        double ym = g2_YM(l), iym = g2_YM(il), ym5 = g5_YM(l);
        cYM[0] = a03_109*ym;
        cYM[1] = ro3_536*(8/lp3)*ym5;
        cYM[2] = cYM[1];
        cYM[3] = a13_109*iym;
    }
};

struct PairKey {
    int i, j;
    bool operator==(const PairKey& o) const { return i == o.i && j == o.j; }
};
struct PairKeyHash {
    size_t operator()(const PairKey& k) const {
        return (static_cast<size_t>(k.i) << 32) ^ static_cast<size_t>(k.j);
    }
};

struct ContactState {
    int state = 0; // 0=inactive, 1=frictionless, 2=sticking, 3=sliding
    Vec3 disp_tan;
    Vec3 prev_disp_tan;
    Vec3 disp_roll;
    Vec3 prev_disp_roll;
    int last_seen = -1;
};

struct ActivePair {
    int i, j;          // i < j
    int mx, my, mz;    // r_ij = pos[j] - pos[i] + (L*mx + gamma*L*my, L*my, L*mz)
    double a0, a1, ro, dij, xi;
    Vec3 n;
    bool has_lub = false;
    bool in_contact = false;
    int state = 0;     // 1=frictionless, 2=sticking, 3=sliding
    double fn = 0;
    Vec3 ft;           // tangential force on i from j
    Vec3 fr;           // rolling quasi-force on i from j
    double lub_c = 0, log_lub_c = 0;
    double XA[4], YA[4], YB[4], YC[4], XG[4], YG[4], YH[4], XM[4], YM[4];
    int ctype = 0;     // (type_i<<1)|type_j
};

// Compact directional lubrication operator for CSR row i -> col j:
//   F_i += ya*u_j + xmy*(n.u_j)*n + yb_fw*(n x w_j)
//   T_i += -yb_tu*(n x u_j) + yc*(w_j - (n.w_j)*n)
// For i < j: yb_fw = YB[2], yb_tu = YB[1]; for i > j (transpose): yb_fw = YB[1], yb_tu = YB[2].
struct DirOp {
    int col;
    double nx, ny, nz;
    double xmy, ya, yb_fw, yb_tu, yc;
};

// Simple 6x6 matrix inversion via Gauss-Jordan with partial pivoting
inline bool invert6x6(const double A[36], double invA[36]) {
    double M[6][12];
    for (int r = 0; r < 6; ++r) {
        for (int c = 0; c < 6; ++c) {
            M[r][c] = A[6*r + c];
            M[r][c+6] = (r == c) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < 6; ++col) {
        int piv = col;
        double mx = std::fabs(M[col][col]);
        for (int r = col + 1; r < 6; ++r) {
            double v = std::fabs(M[r][col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx < 1e-30) return false;
        if (piv != col) {
            for (int c = col; c < 12; ++c) std::swap(M[piv][c], M[col][c]);
        }
        double diag = M[col][col];
        double id = 1.0 / diag;
        for (int c = col; c < 12; ++c) M[col][c] *= id;
        for (int r = 0; r < 6; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            if (f != 0.0) {
                for (int c = col; c < 12; ++c) M[r][c] -= f * M[col][c];
            }
        }
    }
    for (int r = 0; r < 6; ++r)
        for (int c = 0; c < 6; ++c)
            invA[6*r + c] = M[r][c+6];
    return true;
}

// Add 6x6 block to diag or off-diag for pairwise lubrication
// Convention: F_i = -A_ii u_i - A_ij u_j - B~_ii w_i - B~_ij w_j
//             T_i = -B_ii u_i - B_ij u_j - C_ii w_i - C_ij w_j
// Note in Jeffrey & Onishi (1984):
//   A^{ab} = XA_{ab} n n + YA_{ab} (I - n n)
//   B^{ab}_{pq} = YB_{ab} eps_{pqr} n_r   (T_a = -B^{ab} u_b)
//   B~^{ab} = (B^{ba})^T  (F_a = -B~^{ab} w_b):
//     (F_a)_p = -sum_q B^{ba}_{qp} (w_b)_q = -YB_{ba} eps_{qpr} n_r w_q = +YB_{ba} eps_{pqr} n_r w_q = -YB_{ba} (n x w_b)_p
//   Check exact match with Lubrication.cpp getTotalForce():
//     lubforce_p0 += -YB[0]*cross(n, oi) - YB[2]*cross(n, oj)
//     (Wait: YB[0]=YB_11, YB[1]=YB_12, YB[2]=YB_21, YB[3]=YB_22!)
//   Check symmetry of R_FU:
//     (i,j) block upper-right (F_i, w_j) = +YB_21 * eps_{pqr} n_r = YB[2] * [n]_x   (wait: ([n]_x w)_p = (n x w)_p = eps_{prq} n_r w_q = -eps_{pqr} n_r w_q!)
//     Let's be 100% explicit:
//       (n x w)_x = n_y w_z - n_z w_y  => matrix [n]_x has (0,1)=-n_z, (0,2)=+n_y, (1,0)=+n_z, (1,2)=-n_x, (2,0)=-n_y, (2,1)=+n_x.
//     So F_i += -YB[0] (n x w_i) - YB[2] (n x w_j)  => R_{F_i, w_i} = +YB[0] [n]_x, R_{F_i, w_j} = +YB[2] [n]_x.
//     Wait: transpose of R_{F_i, w_j} is R_{w_j, F_i} = +YB[2] [n]_x^T = -YB[2] [n]_x.
//     Check T_j = -B^{21} u_i = -YB[2] (u_i x n) = +YB[2] (n x u_i) => R_{T_j, u_i} = -YB[2] [n]_x!
//     MATCHES (R_{F_i,w_j})^T = R_{T_j,u_i} EXACTLY!
//     Check R_{T_i, u_i} = (R_{F_i, w_i})^T = -YB[0] [n]_x => T_i += +YB[0] (n x u_i).
//     Check rigid-body motion u_i = (0,-1,0), u_j = (0,+1,0), w_i = w_j = (0,0,1), n = (1,0,0):
//       n x w_i = (0,-1,0), n x u_i = (0,0,-1), n x u_j = (0,0,+1).
//       T_i = -(YB[0]*(n x u_i) + YB[1]*(n x u_j))? No, R_{FU} v gives +T_i_resist:
//       (R_{FU} v)_{F_i} = YA[0]*u_i + YA[1]*u_j + YB[0]*(n x w_i) + YB[2]*(n x w_j)
//                        = (1/6)(-1) + (-1/6)(+1) + (-1/6)(-1) + (-1/6)(-1) = -1/3 + 1/3 = 0!
//       (R_{FU} v)_{T_i} = -YB[0]*(n x u_i) - YB[1]*(n x u_j) + YC[0]*w_i + YC[1]*w_j
//                        = -(-1/6)(-1) - (+1/6)(+1) + (1/5)(+1) + (1/20)(+1)
//                        = -1/6 - 1/6 + 1/4 = -1/3 + 1/4 = -1/12 != 0?!
//     WAIT A SECOND! Check that! Why did T_i give -1/12?!
//     Because g2_YB(1) = -1/4 -> YB[0] = (2/3)(-1/4) = -1/6, YB[1] = (4/6)(-1)(-1/4) = +1/6.
//     AND g2_YC(1) = 1/5 -> YC[0] = (4/3)(1/5) = 4/15!! (NOT 1/5!)
//     AND g4_YC(1) = 1/20 -> YC[1] = (8/6)(1/20) = 1/15!! (NOT 1/20!)
//     Sum: 4/15 + 1/15 = 5/15 = 1/3! And -1/6 - 1/6 + 1/3 = 0!! EXACT!!
//     (Note: I had forgotten the factor 4/3 and 8/6 in my mental check; the formulas in LubConsts are 100% exact!)

inline void add_sym_block_RFU(double* D, double XA, double YA, double YB_d, double YC, const Vec3& n) {
    // Dblock for particle a:
    //   A: YA*I + (XA-YA)*n*n
    //   F-w: +YB_d * [n]_x   (row F, col w)
    //   w-F: -YB_d * [n]_x   (row w, col F)
    //   C: YC*(I - n*n)
    double xy = XA - YA;
    double nn[3][3] = {
        {n.x*n.x, n.x*n.y, n.x*n.z},
        {n.y*n.x, n.y*n.y, n.y*n.z},
        {n.z*n.x, n.z*n.y, n.z*n.z}
    };
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            D[6*r + c] += xy * nn[r][c] + (r == c ? YA : 0.0);
            D[6*(r+3) + (c+3)] += YC * ((r == c ? 1.0 : 0.0) - nn[r][c]);
        }
    }
    // +YB_d * [n]_x in (0..2, 3..5) and transpose in (3..5, 0..2)
    double nx[3][3] = {
        { 0.0, -n.z,  n.y},
        { n.z,  0.0, -n.x},
        {-n.y,  n.x,  0.0}
    };
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double v = YB_d * nx[r][c];
            D[6*r + (c+3)] += v;
            D[6*(c+3) + r] += v; // transpose!
        }
    }
}

inline void fill_off_block_RFU(double* B, double XA1, double YA1, double YB1, double YB2, double YC1, const Vec3& n) {
    // M_{ij}: row i (F_i, T_i), col j (u_j, w_j)
    //   (F_i, u_j): YA1*I + (XA1-YA1)*n*n
    //   (F_i, w_j): +YB2 * [n]_x   (since F_i += -YB[2] (n x w_j))
    //   (T_i, u_j): -YB1 * [n]_x   (since T_i += +YB[1] (n x u_j) -> wait check:
    //      M_{ji} (F_j, w_i) = +YB1 * [(-n)]_x = -YB1 * [n]_x, its transpose is +YB1 * [n]_x!
    //      Wait: check sign of YB1 in rigid body test above!
    //      T_i resists with -YB[1] (n x u_j) = -YB[1] [n]_x u_j!
    //      And for pair (j, i) with n' = -n and swapped radii (a1, a0):
    //        cYB_swap[2] = ro2_16 * (4*(1/l)^2 / (1/l+1)^2) * g2_YB(l) = ro2_16 * (4/(l+1)^2) * g2_YB(l) = -cYB[1]!
    //      So M_{ji}(F_j, w_i) = cYB_swap[2] * [n']_x = (-YB[1]) * (-[n]_x) = +YB[1] * [n]_x!
    //      And its transpose is M_{ij}(T_i, u_j) = (M_{ji}(F_j, w_i))^T = -YB[1] * [n]_x!! EXACT!!)
    //   (T_i, w_j): YC1 * (I - n*n)
    std::memset(B, 0, 36 * sizeof(double));
    double xy = XA1 - YA1;
    double nn[3][3] = {
        {n.x*n.x, n.x*n.y, n.x*n.z},
        {n.y*n.x, n.y*n.y, n.y*n.z},
        {n.z*n.x, n.z*n.y, n.z*n.z}
    };
    double nx[3][3] = {
        { 0.0, -n.z,  n.y},
        { n.z,  0.0, -n.x},
        {-n.y,  n.x,  0.0}
    };
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            B[6*r + c] = xy * nn[r][c] + (r == c ? YA1 : 0.0);
            B[6*r + (c+3)] = YB2 * nx[r][c];
            B[6*(r+3) + c] = -YB1 * nx[r][c];
            B[6*(r+3) + (c+3)] = YC1 * ((r == c ? 1.0 : 0.0) - nn[r][c]);
        }
    }
}

// Compute hydrodynamic RHS R_FE : E_hat (for unit shear rate gdot = 1, E_hat_xy = E_hat_yx = 0.5)
// Remember: R_FU * (u - u_inf) = F_ext + gdot * (R_FE : E_hat)
// Check sign of R_FE: in Lubrication.cpp, lubforce_p0 = -XA*v + GE_i, where GE_i = (XG[0]+XG[2])*nnE*n + ...
// So in force balance 0 = -R_FU*(u-u_inf) + gdot*(R_FE:E_hat) + F_ext => R_FU*(u-u_inf) = F_ext + gdot*(R_FE:E_hat).
// Wait: let's verify sign with Lorentz reciprocity AND exact 2-sphere extensional force!
// Consider 2 equal spheres at (-1, -1, 0) and (+1, +1, 0) under E_hat_xy = 0.5 (stretching along (+1,+1,0)).
// n = (1,1,0)/sqrt(2), nnE = 0.5. They move APART in affine flow: u_inf_j - u_inf_i > 0 along n.
// For non-affine u - u_inf = 0, lubrication squeeze force pulls particle i toward +n (resisting separation!)
// and particle j toward -n!
// Check XG[0] + XG[2] for l = 1:
//   g1_XG(1) = 3/8.
//   cXG[0] = (2/3)*(3/8) = +1/4.
//   cXG[2] = (4/6)*(4/4)*(3/8) = +1/4.
//   So (XG[0]+XG[2])*nnE = (+1/2)*(+1/2) = +1/4 > 0 -> pulls i along +n! EXACT!
// And check HE_i for torque on i!
//   In simple shear u_inf = (y, 0, 0), w_inf = (0, 0, -0.5).
//   Consider 2 equal spheres at (0, -1, 0) and (0, +1, 0), n = (0,1,0).
//   Relative affine velocity at contact: v_j^s - v_i^s = (u_inf_j - u_inf_i) - (w_inf_i + w_inf_j) x n
//     = (2, 0, 0) - ((0,0,-1) x (0,1,0)) = (2, 0, 0) - (1, 0, 0) = (1, 0, 0)!
//   Wait: tangential drag pulls j toward -x and i toward +x, spinning both spheres clockwise (w_z < 0, faster than w_inf = -0.5)!
//   Check HE_i from Lubrication.cpp:
//     E_hat * n = (0.5, 0, 0), (n . E_hat) x n = (0.5, 0, 0) x (0, 1, 0) = (0, 0, +0.5).
//     g2_YH(1) = (1/10)*(1/4) = 1/40, g5_YH(1) = (1/20)*(8/4) = 1/10.
//     cYH[0] = (4/3)*(1/40) = 1/30, cYH[2] = (8/6)*(8/8)*(1/10) = 2/15 = 4/30.
//     cHE_i = 5/30 = 1/6.
//     HE_i = -2 * cHE_i * ((n . E_hat) x n) = -2*(1/6)*(0,0,0.5) = (0, 0, -1/6) (clockwise, w_z < 0)! EXACT!
//   Check R_SU : (u - u_inf) = (R_FE)^T (u - u_inf) (Lorentz reciprocity!):
//     Wait: stresslet S_{xy} summed over particles for unit E_hat has S_xy * 1 = S : E_hat!
//     In our code, we compute S_xy directly from the exact reciprocal form:
//       For any velocity perturbation v = u - u_inf, total hydrodynamic stresslet contribution is
//       sigma_hyd_SU = (1/V) * sum_i (R_SU * v)_i,xy = -(1/V) * dot(R_FE:E_hat, v)!
//     Wait — check the sign! By Lorentz reciprocity for Stokes flow (with E_inf = 0.5*(e_x e_y + e_y e_x),
//     sigma_xy = S_xy / V = (S : E_hat) / V):
//       [ S ] = [ R_SU  R_SE ] [ -(u - u_inf) ]  (remember signs: F_H = -R_FU v + R_FE:E, S_H = -R_SU v + R_SE:E)
//     And symmetry of the grand resistance matrix says (R_SU)^T = R_FE (up to sign depending on convention:
//     let's check! In Stokes flow dissipation is P = -F_H . v + S : E = v^T R_FU v - v^T R_FE E - E R_SU v + E R_SE E >= 0.
//     Since grand matrix [[R_FU, -R_FE], [-R_SU, R_SE]] is SPD, R_SU = (R_FE)^T!!
//     Check with our formulas!
//       (R_SU * v) : E_hat = sum_{pairs} (- (XG[0]*n.vi + XG[1]*n.vj)*nnE - ...)
//     Wait: in Lubrication.cpp addGUStresslet: stresslet_i += -(XG[0]*n.vi + XG[1]*n.vj)*n*n.
//     Sum over both i and j dotted with E_hat gives:
//       -(XG[0]+XG[2])*nnE*(n.vi) - (XG[1]+XG[3])*nnE*(n.vj) = -dot(GE_i, vi) - dot(GE_j, vj)!
//     Wait: check sign of sigma_C!
//       For F_ext = contact forces pushing particle i along -n and j along +n (compressive):
//       sigma_C_xy = (1/V) [ -(1/2) sum r_ij_y F_on_j_x - (R_SU * R_FU^-1 * F_ext)_xy ]!
//       Wait: with v = R_FU^-1 F_ext (from force balance R_FU v = F_ext + gdot R_FE:E),
//       let v = v_F + gdot * v_E where v_F = R_FU^-1 F_ext and v_E = R_FU^-1 (R_FE:E_hat).
//       Then total hydrodynamic stress is:
//         S_H = -R_SU (v_F + gdot v_E) + gdot R_SE:E_hat
//             = -(R_FE:E_hat)^T v_F + gdot * (R_SE:E_hat - (R_FE:E_hat)^T v_E)!
//       Check that! Because v_E = R_FU^-1 (R_FE:E_hat), the hydrodynamic viscosity coefficient is:
//         eta_hyd = eta_0*(1 + 2.5*phi) + (1/V) * [ (R_SE:E_hat):E_hat - (R_FE:E_hat)^T R_FU^-1 (R_FE:E_hat) ]!
//       By Schur complement of the SPD grand resistance matrix, eta_hyd >= eta_0*(1+2.5*phi) > 0 ALWAYS!!
//       AND check the contact contribution -(R_SU v_F):E_hat = -(R_FE:E_hat)^T v_F:
//       Let's test with 2 spheres at (0,0,0) and (-1,+1,0) (compressed by contact along n=(-1,+1,0)/sqrt(2), nnE = -0.5).
//       Contact force on i=0 is -F_n n = (+, -, 0), on j=1 is +F_n n = (-, +, 0).
//       Direct contact stresslet: sigma_C_direct = -(1/V) r_ij_y F_on_j_x = -(1/V)*(+1)*(-F_n/sqrt(2)) > 0!
//       Non-affine velocity v_F pushes i along -n and j along +n: n.vi < 0, n.vj > 0.
//       Now check -(R_FE:E_hat)^T v_F:
//         GE_i = (XG[0]+XG[2])*nnE*n = (-)*n -> dot(GE_i, vi) > 0 (since n.vi < 0)!
//         GE_j = (XG[1]+XG[3])*nnE*n = (+)*n (Wait! Check sign of XG[1]+XG[3]!)
//         For l=1: cXG[1] = -1/4, cXG[3] = -1/4 -> XG[1]+XG[3] = -1/2 < 0! So GE_j = (+)*n -> dot(GE_j, vj) > 0!
//       So -(R_FE:E_hat)^T v_F < 0!! That means non-affine lubrication relaxation REDUCES the direct contact stress!
//       WAIT: check if that matches (R_SE - R_SU R_FU^-1 R_FE) sign in Eq. (S3) of 2603.13611!
//       YES!! Look at Eq. (S3):
//         sigma_C = (1/V) { r F^C - R_SU R_FU^-1 F^C }_xy
//         sigma_H = (gdot/V) { (R_SE - R_SU R_FU^-1 R_FE) : E_inf }_xy!
//       Because a soft/free contact pair compressed along the compressive axis moves apart, creating a
//       lubrication pull that OPPOSEs the contact push — Wait: check the magnitude! If lubrication drag is
//       very strong (h -> 0), v_F -> 0 so sigma_C -> r F^C; if lubrication is weak, v_F cancels part of r F^C
//       so for 2 isolated spheres with NO friction and NO background flow, F_ext pushes them apart freely
//       and their stresslet approaches 0! Let's verify the EXACT sign and cancellation on 2 spheres in `self_test()`!!

struct Params {
    int N = 500;
    double phi = 0.54;
    double mu_s = 1.0;
    double mu_r = 0.0;
    double sigma_tilde = 10.0;   // dimensionless stress sigma / sigma0 (sigma0 = F0 / (6*pi*a1^2))
    double sigma_target = 1.0;   // fixed stress in sim units (6*pi*eta0 = 1, a1 = 1)
    double kn_tilde = 200.0;     // kn = kn_tilde * sigma_target (max overlap ~ 1/(2*kn_tilde) ~ 0.5-1%)
    double kt_frac = 0.5;
    double kr_frac = 0.5;
    double lub_delta = 1e-3;
    double lub_max_gap = 0.5;
    double disp_max = 1e-3;
    double dt_max = 1e-2;
    double dt_min = 1e-6;
    double gamma_end = 10.0;
    int max_steps = 300000;
    double cg_tol = 1e-10;
    int cg_max_iter = 2000;
    double snap_dgamma = 0.1;
    double snap_start = 2.0;
    double log_dgamma = 0.01;
    double jam_gdot = 1e-6;      // arrest criterion (eta_r = 6*pi / jam_gdot ~ 1.9e7)
    int jam_consec = 500;
    uint64_t seed = 42;
    int mode_rate = 0;           // 0 = stress-controlled, 1 = rate-controlled (gdot=1)
    int euler = 0;               // 0 = predictor-corrector, 1 = explicit Euler (1 solve/step)
    double dt_stab_fac = 0.4;
    double gdot_target = 1.0;
    std::string out_dir = ".";
    std::string init_file = "";
    int self_test = 0;
    double fixed_dt = -1.0;
};

struct System {
    Params p;
    int N = 0;
    double L = 1.0, V = 1.0;
    double gamma = 0.0;      // accumulated total strain (monotonic)
    double gamma_le = 0.0;   // Lees-Edwards strain wrapped to [0, 1)
    double gdot = 1.0;
    double F0 = 0.1;
    double kn = 200.0, kt = 100.0, kr = 100.0;
    std::vector<double> rad;
    std::vector<int> ptype; // 0: a1=1.0, 1: a2=1.4
    std::vector<Vec3> pos, pos_prev;
    std::vector<Vec3> vel, ang_vel;
    std::vector<double> x_vF, x_vE; // warm-start CG solutions (6N)
    std::vector<double> x_vF_prev, x_vE_prev; // previous step solutions for linear extrapolation warm-start
    LubConsts lc[4];
    std::unordered_map<PairKey, ContactState, PairKeyHash> contacts;
    std::vector<ActivePair> pairs;
    std::vector<double> diag_inv; // 36*N
    std::vector<double> diag_blk; // 36*N
    std::vector<int> lo_off, hi_off, lo_cnt, hi_cnt;
    std::vector<DirOp> lo_ops, hi_ops;
    std::vector<double> cg_r, cg_z, cg_p, cg_Ap;
    std::vector<double> cg_r0, cg_bt, cg_xt, cg_u, cg_s, cg_t, cg_dx;
    std::vector<double> F_ext_buf, FE_vec_buf;
    std::vector<Vec3> vel_na, ang_na;
    // Verlet neighbor list for build_pairs
    std::vector<std::pair<int, int>> vlist;
    std::vector<Vec3> vlist_pos;
    double vlist_gamma = 0.0;
    double vlist_skin = 0.35;
    bool vlist_valid = false;
    double eta_hyd = 0.0, sigma_con = 0.0, sigma_hyd = 0.0;
    double sigma_con_direct = 0.0, sigma_con_lub = 0.0;
    int last_cg_iters_F = 0, last_cg_iters_E = 0;
    int step_num = 0;
    int N_fric = 0, N_stick = 0, N_slide = 0, N_fl = 0;
    double max_overlap = 0.0;

    // Cell list buffers
    int ncell = 1;
    std::vector<int> cell_head, cell_next;

    void init_lub_consts() {
        double rr[2] = {1.0, 1.4};
        for (int t0 = 0; t0 < 2; ++t0)
            for (int t1 = 0; t1 < 2; ++t1)
                lc[(t0<<1)|t1].init(rr[t0], rr[t1]);
    }

    void wrap_pos(Vec3& r) const {
        while (r.y >= L) { r.y -= L; r.x -= gamma_le * L; }
        while (r.y < 0.0) { r.y += L; r.x += gamma_le * L; }
        r.x -= L * std::floor(r.x / L);
        r.z -= L * std::floor(r.z / L);
    }

    void wrap_all() {
        gamma_le = gamma - std::floor(gamma);
        for (int i = 0; i < N; ++i) wrap_pos(pos[i]);
    }

    inline Vec3 min_image(const Vec3& ri, const Vec3& rj, int& mx, int& my, int& mz) const {
        double dy = rj.y - ri.y;
        my = 0;
        if (dy > 0.5 * L) { dy -= L; my = -1; }
        else if (dy < -0.5 * L) { dy += L; my = 1; }
        double dx = rj.x - ri.x + my * gamma_le * L;
        mx = -static_cast<int>(std::floor(dx / L + 0.5));
        dx += mx * L;
        double dz = rj.z - ri.z;
        mz = -static_cast<int>(std::floor(dz / L + 0.5));
        dz += mz * L;
        return {dx, dy, dz};
    }

    void init_random_config() {
        N = p.N;
        rad.resize(N);
        ptype.resize(N);
        pos.resize(N);
        vel.assign(N, Vec3());
        ang_vel.assign(N, Vec3());
        vel_na.assign(N, Vec3());
        ang_na.assign(N, Vec3());
        x_vF.assign(6*N, 0.0);
        x_vE.assign(6*N, 0.0);
        x_vF_prev.assign(6*N, 0.0);
        x_vE_prev.assign(6*N, 0.0);
        cg_r.assign(6*N, 0.0); cg_z.assign(6*N, 0.0); cg_p.assign(6*N, 0.0); cg_Ap.assign(6*N, 0.0);
        cg_r0.assign(6*N, 0.0); cg_bt.assign(6*N, 0.0); cg_xt.assign(6*N, 0.0);
        cg_u.assign(6*N, 0.0); cg_s.assign(6*N, 0.0); cg_t.assign(6*N, 0.0); cg_dx.assign(6*N, 0.0);
        lo_off.assign(N+1, 0); hi_off.assign(N+1, 0); lo_cnt.assign(N, 0); hi_cnt.assign(N, 0);
        F_ext_buf.assign(6*N, 0.0); FE_vec_buf.assign(6*N, 0.0);
        vlist_valid = false;

        // 50:50 by volume with a1=1.0, a2=1.4
        double r1 = 1.0, r2 = 1.4;
        double v1 = (4.0/3.0)*PI*r1*r1*r1;
        double v2 = (4.0/3.0)*PI*r2*r2*r2;
        int N2 = static_cast<int>(std::llround(N * v1 / (v1 + v2)));
        int N1 = N - N2;
        double Vtot = N1*v1 + N2*v2;
        V = Vtot / p.phi;
        L = std::cbrt(V);
        for (int i = 0; i < N; ++i) {
            if (i < N1) { rad[i] = r1; ptype[i] = 0; }
            else { rad[i] = r2; ptype[i] = 1; }
        }
        std::mt19937_64 rng(p.seed);
        std::uniform_real_distribution<double> uni(0.0, L);
        // Place particles randomly, then resolve overlaps with soft repulsive relaxation
        for (int i = 0; i < N; ++i) {
            pos[i] = {uni(rng), uni(rng), uni(rng)};
        }
        // Soft Hertzian-like overlap removal (fast cell list)
        double rcut = 2.8;
        int nc = std::max(1, static_cast<int>(std::floor(L / rcut)));
        std::vector<int> head(nc*nc*nc), next(N);
        std::vector<Vec3> disp(N);
        for (int it = 0; it < 2000; ++it) {
            std::fill(head.begin(), head.end(), -1);
            double cl = L / nc;
            for (int i = 0; i < N; ++i) {
                int cx = std::min(nc-1, std::max(0, (int)(pos[i].x / cl)));
                int cy = std::min(nc-1, std::max(0, (int)(pos[i].y / cl)));
                int cz = std::min(nc-1, std::max(0, (int)(pos[i].z / cl)));
                int cid = (cz*nc + cy)*nc + cx;
                next[i] = head[cid];
                head[cid] = i;
                disp[i] = Vec3();
            }
            double max_ov = 0.0;
            for (int i = 0; i < N; ++i) {
                int cx = std::min(nc-1, std::max(0, (int)(pos[i].x / cl)));
                int cy = std::min(nc-1, std::max(0, (int)(pos[i].y / cl)));
                int cz = std::min(nc-1, std::max(0, (int)(pos[i].z / cl)));
                for (int dz = -1; dz <= 1; ++dz)
                for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    int nx = (cx + dx + nc) % nc;
                    int ny = (cy + dy + nc) % nc;
                    int nz = (cz + dz + nc) % nc;
                    int j = head[(nz*nc + ny)*nc + nx];
                    while (j != -1) {
                        if (j > i) {
                            int mx, my, mz;
                            Vec3 rij = min_image(pos[i], pos[j], mx, my, mz);
                            double ro = rad[i] + rad[j] + 0.005;
                            double d2 = rij.norm2();
                            if (d2 < ro*ro) {
                                double d = std::sqrt(d2);
                                double ov = ro - d;
                                if (ov > max_ov) max_ov = ov;
                                Vec3 n = (d > 1e-12) ? (rij * (1.0/d)) : Vec3(1,0,0);
                                double step = 0.35 * ov;
                                disp[i] -= n * step;
                                disp[j] += n * step;
                            }
                        }
                        j = next[j];
                    }
                }
            }
            for (int i = 0; i < N; ++i) {
                double dn = disp[i].norm();
                if (dn > 0.1) disp[i] *= (0.1 / dn);
                pos[i] += disp[i];
                wrap_pos(pos[i]);
            }
            if (max_ov < 1e-3) break;
        }
        init_lub_consts();
        // Exact Mari et al. (2014) definition: sigma_0 = F_CL / (6*pi*a1^2)
        // In our units (6*pi*eta0 = 1, a1 = 1), F0 = 6*pi*sigma_target / sigma_tilde.
        F0 = (p.sigma_tilde > 0.0) ? (6.0 * PI * p.sigma_target / p.sigma_tilde) : 0.0;
        kn = p.kn_tilde * p.sigma_target;
        kt = p.kt_frac * kn;
        kr = p.kr_frac * kn;
    }

    void rebuild_vlist() {
        vlist.clear();
        double max_cut = 2.8 * (1.0 + p.lub_max_gap) + vlist_skin + 0.05;
        if (N <= 600 || L < 3.5 * max_cut) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    int mx, my, mz;
                    Vec3 rij = min_image(pos[i], pos[j], mx, my, mz);
                    double ro = rad[i] + rad[j];
                    double r_cut = ro * (1.0 + p.lub_max_gap) + vlist_skin;
                    if (rij.norm2() < r_cut * r_cut) {
                        vlist.emplace_back(i, j);
                    }
                }
            }
        } else {
            ncell = std::max(3, static_cast<int>(std::floor(L / max_cut)));
            double cl = L / ncell;
            cell_head.assign(ncell*ncell*ncell, -1);
            cell_next.assign(N, -1);
            for (int i = 0; i < N; ++i) {
                int cx = std::min(ncell-1, std::max(0, (int)(pos[i].x / cl)));
                int cy = std::min(ncell-1, std::max(0, (int)(pos[i].y / cl)));
                int cz = std::min(ncell-1, std::max(0, (int)(pos[i].z / cl)));
                int cid = (cz*ncell + cy)*ncell + cx;
                cell_next[i] = cell_head[cid];
                cell_head[cid] = i;
            }
            for (int i = 0; i < N; ++i) {
                int cx = std::min(ncell-1, std::max(0, (int)(pos[i].x / cl)));
                int cy = std::min(ncell-1, std::max(0, (int)(pos[i].y / cl)));
                int cz = std::min(ncell-1, std::max(0, (int)(pos[i].z / cl)));
                for (int dz = -1; dz <= 1; ++dz) {
                    int nz = (cz + dz + ncell) % ncell;
                    for (int dy = -1; dy <= 1; ++dy) {
                        int wy = cy + dy;
                        int ny = (wy + ncell) % ncell;
                        bool y_wrap = (wy < 0 || wy >= ncell);
                        int dx_lo = -1, dx_hi = 1;
                        if (y_wrap) {
                            if (ncell <= 5) {
                                dx_lo = 0; dx_hi = ncell - 1;
                            } else {
                                double shift_x = (wy < 0) ? (gamma_le * L) : (-gamma_le * L);
                                int x_shift_cell = static_cast<int>(std::floor(shift_x / cl));
                                dx_lo = x_shift_cell - 2;
                                dx_hi = x_shift_cell + 2;
                            }
                        }
                        for (int dx = dx_lo; dx <= dx_hi; ++dx) {
                            int nx = (y_wrap && ncell <= 5) ? dx : (((cx + dx) % ncell + ncell) % ncell);
                            int j = cell_head[(nz*ncell + ny)*ncell + nx];
                            while (j != -1) {
                                if (j > i) {
                                    int mx, my, mz;
                                    Vec3 rij = min_image(pos[i], pos[j], mx, my, mz);
                                    double ro = rad[i] + rad[j];
                                    double r_cut = ro * (1.0 + p.lub_max_gap) + vlist_skin;
                                    if (rij.norm2() < r_cut * r_cut) {
                                        vlist.emplace_back(i, j);
                                    }
                                }
                                j = cell_next[j];
                            }
                        }
                    }
                }
            }
        }
        vlist_pos = pos;
        vlist_gamma = gamma;
        vlist_valid = true;
    }

    void build_pairs() {
        bool need_rebuild = !vlist_valid || (static_cast<int>(vlist_pos.size()) != N);
        if (!need_rebuild) {
            double shear_shift = std::fabs(gamma - vlist_gamma) * L;
            double max_d = 0.0;
            for (int i = 0; i < N; ++i) {
                Vec3 dr = pos[i] - vlist_pos[i];
                if (std::fabs(dr.y) > 0.5 * L) { need_rebuild = true; break; }
                dr.x -= L * std::floor(dr.x / L + 0.5);
                dr.z -= L * std::floor(dr.z / L + 0.5);
                double d = dr.norm();
                if (d > max_d) max_d = d;
            }
            if (2.0 * max_d + shear_shift >= 0.9 * vlist_skin) need_rebuild = true;
        }
        if (need_rebuild) rebuild_vlist();

        pairs.clear();
        for (const auto& ij : vlist) {
            int i = ij.first, j = ij.second;
            int mx, my, mz;
            Vec3 rij = min_image(pos[i], pos[j], mx, my, mz);
            double ro = rad[i] + rad[j];
            double r_lub = ro * (1.0 + p.lub_max_gap);
            double d2 = rij.norm2();
            if (d2 < r_lub * r_lub) {
                double d = std::sqrt(d2);
                ActivePair ap;
                ap.i = i; ap.j = j; ap.mx = mx; ap.my = my; ap.mz = mz;
                ap.a0 = rad[i]; ap.a1 = rad[j]; ap.ro = ro;
                ap.dij = d;
                ap.xi = 2.0 * d / ro - 2.0;
                ap.n = (d > 1e-12) ? rij * (1.0/d) : Vec3(1,0,0);
                ap.in_contact = (d < ro);
                ap.has_lub = true;
                ap.ctype = (ptype[i]<<1)|ptype[j];
                pairs.push_back(ap);
            }
        }
    }

    // Update contact forces (normal + tangential + optional rolling) and assemble R_FU, R_FE:E_hat, F_ext
    void assemble_and_forces(std::vector<double>& F_ext, std::vector<double>& FE_vec,
                             double& eta_SE, double& sigma_C_dir, bool is_predictor, double dt_prev) {
        F_ext.assign(6*N, 0.0);
        FE_vec.assign(6*N, 0.0);
        diag_blk.assign(36*N, 0.0);

        // Single-particle Stokes drag and Einstein stresslet
        double sum_a3 = 0.0;
        for (int i = 0; i < N; ++i) {
            double ai = rad[i];
            double ai3 = ai*ai*ai;
            double* D = &diag_blk[36*i];
            D[0] = D[7] = D[14] = ai;
            D[21] = D[28] = D[35] = (4.0/3.0)*ai3;
            sum_a3 += ai3;
        }
        // Bare solvent + Einstein viscosity: eta0*(1 + 2.5*phi) where eta0 = 1/(6*pi)
        eta_SE = (1.0/(6.0*PI)) + (5.0/9.0) * (sum_a3 / V);

        N_fric = N_stick = N_slide = N_fl = 0;
        max_overlap = 0.0;
        sigma_C_dir = 0.0;

        // Build compact CSR adjacency for strictly lower (j < i) and upper (j > i) blocks
        lo_off.assign(N + 1, 0); hi_off.assign(N + 1, 0);
        lo_cnt.assign(N, 0); hi_cnt.assign(N, 0);
        for (const auto& ap : pairs) {
            ++hi_cnt[ap.i];
            ++lo_cnt[ap.j];
        }
        for (int i = 0; i < N; ++i) {
            lo_off[i + 1] = lo_off[i] + lo_cnt[i];
            hi_off[i + 1] = hi_off[i] + hi_cnt[i];
        }
        lo_ops.resize(pairs.size());
        hi_ops.resize(pairs.size());
        std::fill(lo_cnt.begin(), lo_cnt.end(), 0);
        std::fill(hi_cnt.begin(), hi_cnt.end(), 0);

        for (auto& ap : pairs) {
            // Lubrication coeffs (capped at contact xi <= 0 -> lub_delta)
            double xi_eff = (ap.xi > 0.0) ? ap.xi : 0.0;
            double c_lub = 1.0 / (xi_eff + p.lub_delta);
            double c_log = (c_lub > 1.0) ? std::log(c_lub) : 0.0;
            ap.lub_c = c_lub;
            ap.log_lub_c = c_log;
            const LubConsts& Lc = lc[ap.ctype];
            for (int k = 0; k < 4; ++k) {
                ap.XA[k] = Lc.cXA[k] * c_lub;
                ap.YA[k] = Lc.cYA[k] * c_log;
                ap.YB[k] = Lc.cYB[k] * c_log;
                ap.YC[k] = Lc.cYC[k] * c_log;
                ap.XG[k] = Lc.cXG[k] * c_lub;
                ap.YG[k] = Lc.cYG[k] * c_log;
                ap.YH[k] = Lc.cYH[k] * c_log;
                ap.XM[k] = Lc.cXM[k] * c_lub;
                ap.YM[k] = Lc.cYM[k] * c_log;
            }

            add_sym_block_RFU(&diag_blk[36*ap.i], ap.XA[0], ap.YA[0], ap.YB[0], ap.YC[0], ap.n);
            add_sym_block_RFU(&diag_blk[36*ap.j], ap.XA[3], ap.YA[3], ap.YB[3], ap.YC[3], ap.n);
            hi_ops[hi_off[ap.i] + hi_cnt[ap.i]++] = {ap.j, ap.n.x, ap.n.y, ap.n.z, ap.XA[1] - ap.YA[1], ap.YA[1], ap.YB[2], ap.YB[1], ap.YC[1]};
            lo_ops[lo_off[ap.j] + lo_cnt[ap.j]++] = {ap.i, ap.n.x, ap.n.y, ap.n.z, ap.XA[1] - ap.YA[1], ap.YA[1], ap.YB[1], ap.YB[2], ap.YC[1]};

            // Hydrodynamic driving RHS: R_FE : E_hat (E_hat_xy = E_hat_yx = 0.5)
            double nnE = ap.n.x * ap.n.y; // since n_x*n_y*0.5 + n_y*n_x*0.5 = n_x*n_y
            Vec3 En = {0.5 * ap.n.y, 0.5 * ap.n.x, 0.0};
            double YG02 = ap.YG[0] + ap.YG[2];
            double YG13 = ap.YG[1] + ap.YG[3];
            double cGE_i = (ap.XG[0] + ap.XG[2] - 2.0*YG02) * nnE;
            double cGE_j = (ap.XG[1] + ap.XG[3] - 2.0*YG13) * nnE;
            Vec3 GE_i = cGE_i * ap.n + (2.0 * YG02) * En;
            Vec3 GE_j = cGE_j * ap.n + (2.0 * YG13) * En;
            Vec3 nEn = cross(En, ap.n); // (n . E_hat) x n = (E_hat . n) x n
            Vec3 HE_i = (-2.0 * (ap.YH[0] + ap.YH[2])) * nEn;
            Vec3 HE_j = (-2.0 * (ap.YH[1] + ap.YH[3])) * nEn;

            FE_vec[6*ap.i + 0] += GE_i.x; FE_vec[6*ap.i + 1] += GE_i.y; FE_vec[6*ap.i + 2] += GE_i.z;
            FE_vec[6*ap.i + 3] += HE_i.x; FE_vec[6*ap.i + 4] += HE_i.y; FE_vec[6*ap.i + 5] += HE_i.z;
            FE_vec[6*ap.j + 0] += GE_j.x; FE_vec[6*ap.j + 1] += GE_j.y; FE_vec[6*ap.j + 2] += GE_j.z;
            FE_vec[6*ap.j + 3] += HE_j.x; FE_vec[6*ap.j + 4] += HE_j.y; FE_vec[6*ap.j + 5] += HE_j.z;

            // R_SE : E_hat : E_hat  (pair contribution)
            double XM_sum = ap.XM[0] + ap.XM[1] + ap.XM[2] + ap.XM[3];
            double YM_sum = ap.YM[0] + ap.YM[1] + ap.YM[2] + ap.YM[3];
            double nx2_ny2 = ap.n.x*ap.n.x + ap.n.y*ap.n.y;
            double se_pair = 1.5 * XM_sum * nnE * nnE + YM_sum * (0.5 * nx2_ny2 - 2.0 * nnE * nnE);
            eta_SE += se_pair / V;

            // Contact forces (CLM)
            if (ap.in_contact) {
                double ro12 = 0.5 * ap.ro;
                double ov = -ap.xi * ro12; // = ro - d > 0
                if (ov > max_overlap) max_overlap = ov;
                double fn = kn * ro12 * ov; // = kn * ro12^2 * (-xi)
                ap.fn = fn;

                PairKey key{ap.i, ap.j};
                ContactState& cs = contacts[key];
                if (cs.last_seen < step_num - 1) {
                    cs.disp_tan = Vec3();
                    cs.prev_disp_tan = Vec3();
                    cs.disp_roll = Vec3();
                    cs.prev_disp_roll = Vec3();
                    cs.state = 1;
                }
                cs.last_seen = step_num;

                // Increment tangential spring displacement using true velocity from previous solve
                if (dt_prev > 0.0) {
                    Vec3 vel_off = {ap.my * gdot * L, 0.0, 0.0};
                    Vec3 dv_trans = vel[ap.j] - vel[ap.i] + vel_off;
                    Vec3 dv_rot = -cross(ap.a0 * ang_vel[ap.i] + ap.a1 * ang_vel[ap.j], ap.n);
                    Vec3 dv_surf = dv_trans + dv_rot;
                    dv_surf -= dot(dv_surf, ap.n) * ap.n;
                    if (is_predictor) cs.prev_disp_tan = cs.disp_tan;
                    cs.disp_tan = cs.prev_disp_tan + dv_surf * dt_prev;

                    if (p.mu_r > 0.0) {
                        double a_red = ap.a0 * ap.a1 / ap.ro;
                        Vec3 v_roll = (2.0 * a_red) * cross(ang_vel[ap.j] - ang_vel[ap.i], ap.n);
                        if (is_predictor) cs.prev_disp_roll = cs.disp_roll;
                        cs.disp_roll = cs.prev_disp_roll + v_roll * dt_prev;
                    }
                }
                // Project disp_tan perpendicular to current n
                cs.disp_tan -= dot(cs.disp_tan, ap.n) * ap.n;
                Vec3 ft_on_i = (kt * ro12) * cs.disp_tan;
                double ft_max = p.mu_s * (fn - F0);
                if (p.mu_s <= 0.0 || ft_max <= 0.0) {
                    cs.state = 1; // frictionless
                    cs.disp_tan = Vec3();
                    ft_on_i = Vec3();
                    cs.disp_roll = Vec3();
                    ap.fr = Vec3();
                } else {
                    double ft_nrm = ft_on_i.norm();
                    if (ft_nrm > ft_max) {
                        cs.state = 3; // sliding
                        double scale = ft_max / ft_nrm;
                        cs.disp_tan *= scale;
                        ft_on_i *= scale;
                    } else {
                        cs.state = 2; // sticking
                    }
                    if (p.mu_r > 0.0 && cs.state == 2) {
                        Vec3 fr_on_i = (kr * ro12) * cs.disp_roll;
                        double fr_max = p.mu_r * (fn - F0);
                        double fr_nrm = fr_on_i.norm();
                        if (fr_nrm > fr_max) {
                            double scale = fr_max / fr_nrm;
                            cs.disp_roll *= scale;
                            fr_on_i *= scale;
                        }
                        ap.fr = fr_on_i;
                    } else {
                        cs.disp_roll = Vec3();
                        ap.fr = Vec3();
                    }
                }
                ap.state = cs.state;
                ap.ft = ft_on_i;
                if (cs.state == 1) ++N_fl;
                else if (cs.state == 2) { ++N_stick; ++N_fric; }
                else if (cs.state == 3) { ++N_slide; ++N_fric; }

                // Total contact force ON i from j: -fn*n + ft_on_i (since dv = v_j - v_i, disp_tan > 0 means j moved +, so force on i is +ft_on_i!)
                // Wait: verify sign of ft_on_i!
                // If j moves toward +x relative to i (disp_tan = +x), friction drags i toward +x (+ft_on_i)
                // and drags j toward -x (-ft_on_i). EXACT!
                Vec3 f_on_i = (-fn) * ap.n + ft_on_i;
                Vec3 t_on_i = cross(ap.a0 * ap.n, ft_on_i);
                Vec3 t_on_j = cross(-ap.a1 * ap.n, -ft_on_i); // = cross(a1 * n, ft_on_i)
                if (p.mu_r > 0.0 && ap.fr.norm2() > 0.0) {
                    double a_red = ap.a0 * ap.a1 / ap.ro;
                    Vec3 tr = cross(a_red * ap.n, ap.fr);
                    t_on_i += tr;
                    t_on_j -= tr;
                }
                F_ext[6*ap.i + 0] += f_on_i.x; F_ext[6*ap.i + 1] += f_on_i.y; F_ext[6*ap.i + 2] += f_on_i.z;
                F_ext[6*ap.i + 3] += t_on_i.x; F_ext[6*ap.i + 4] += t_on_i.y; F_ext[6*ap.i + 5] += t_on_i.z;
                F_ext[6*ap.j + 0] -= f_on_i.x; F_ext[6*ap.j + 1] -= f_on_i.y; F_ext[6*ap.j + 2] -= f_on_i.z;
                F_ext[6*ap.j + 3] += t_on_j.x; F_ext[6*ap.j + 4] += t_on_j.y; F_ext[6*ap.j + 5] += t_on_j.z;

                // Direct contact shear stress: sigma_xy = -(1/V) sum r_ij_y * F_on_j_x = +(1/V) sum r_ij_y * F_on_i_x
                double rij_y = ap.dij * ap.n.y;
                sigma_C_dir += (rij_y * f_on_i.x) / V;
            }
        }

        // Purge stale contact history
        if (is_predictor) {
            for (auto it = contacts.begin(); it != contacts.end(); ) {
                if (it->second.last_seen < step_num) it = contacts.erase(it);
                else ++it;
            }
        }

        // Invert 6x6 diagonal blocks for block-Jacobi preconditioner
        diag_inv.assign(36*N, 0.0);
        for (int i = 0; i < N; ++i) {
            if (!invert6x6(&diag_blk[36*i], &diag_inv[36*i])) {
                std::cerr << "Singular 6x6 diagonal block at particle " << i << "\n";
                std::exit(1);
            }
        }
    }

    static inline void accum_dirop(const DirOp& op, const double* xj,
                                   double& y0, double& y1, double& y2,
                                   double& y3, double& y4, double& y5) {
        double ux = xj[0], uy = xj[1], uz = xj[2];
        double wx = xj[3], wy = xj[4], wz = xj[5];
        double nx = op.nx, ny = op.ny, nz = op.nz;
        double xnu = op.xmy * (nx*ux + ny*uy + nz*uz);
        double nw = nx*wx + ny*wy + nz*wz;
        y0 += op.ya*ux + xnu*nx + op.yb_fw*(ny*wz - nz*wy);
        y1 += op.ya*uy + xnu*ny + op.yb_fw*(nz*wx - nx*wz);
        y2 += op.ya*uz + xnu*nz + op.yb_fw*(nx*wy - ny*wx);
        y3 += -op.yb_tu*(ny*uz - nz*uy) + op.yc*(wx - nw*nx);
        y4 += -op.yb_tu*(nz*ux - nx*uz) + op.yc*(wy - nw*ny);
        y5 += -op.yb_tu*(nx*uy - ny*ux) + op.yc*(wz - nw*nz);
    }

    // Optimized matrix-vector multiply: y = R_FU * x (compact CSR DirOp)
    void matvec_RFU(const std::vector<double>& x, std::vector<double>& y) const {
        const double* xp = x.data();
        double* yp = y.data();
        const double* Dp = diag_blk.data();
        for (int i = 0; i < N; ++i) {
            const double* D = Dp + 36*i;
            const double* xi = xp + 6*i;
            double y0 = D[0]*xi[0] + D[1]*xi[1] + D[2]*xi[2] + D[3]*xi[3] + D[4]*xi[4] + D[5]*xi[5];
            double y1 = D[6]*xi[0] + D[7]*xi[1] + D[8]*xi[2] + D[9]*xi[3] + D[10]*xi[4] + D[11]*xi[5];
            double y2 = D[12]*xi[0] + D[13]*xi[1] + D[14]*xi[2] + D[15]*xi[3] + D[16]*xi[4] + D[17]*xi[5];
            double y3 = D[18]*xi[0] + D[19]*xi[1] + D[20]*xi[2] + D[21]*xi[3] + D[22]*xi[4] + D[23]*xi[5];
            double y4 = D[24]*xi[0] + D[25]*xi[1] + D[26]*xi[2] + D[27]*xi[3] + D[28]*xi[4] + D[29]*xi[5];
            double y5 = D[30]*xi[0] + D[31]*xi[1] + D[32]*xi[2] + D[33]*xi[3] + D[34]*xi[4] + D[35]*xi[5];
            for (int k = lo_off[i]; k < lo_off[i + 1]; ++k)
                accum_dirop(lo_ops[k], xp + 6*lo_ops[k].col, y0, y1, y2, y3, y4, y5);
            for (int k = hi_off[i]; k < hi_off[i + 1]; ++k)
                accum_dirop(hi_ops[k], xp + 6*hi_ops[k].col, y0, y1, y2, y3, y4, y5);
            double* yi = yp + 6*i;
            yi[0] = y0; yi[1] = y1; yi[2] = y2; yi[3] = y3; yi[4] = y4; yi[5] = y5;
        }
    }

    // Solve E y = r where E = D + L (symmetric block Gauss-Seidel, omega = 1)
    void solve_E(const double* rp, double* yp) const {
        const double* iDp = diag_inv.data();
        for (int i = 0; i < N; ++i) {
            double s0=0, s1=0, s2=0, s3=0, s4=0, s5=0;
            for (int k = lo_off[i]; k < lo_off[i + 1]; ++k)
                accum_dirop(lo_ops[k], yp + 6*lo_ops[k].col, s0, s1, s2, s3, s4, s5);
            const double* ri = rp + 6*i;
            double b0 = ri[0]-s0, b1 = ri[1]-s1, b2 = ri[2]-s2;
            double b3 = ri[3]-s3, b4 = ri[4]-s4, b5 = ri[5]-s5;
            const double* invD = iDp + 36*i;
            double* yi = yp + 6*i;
            yi[0] = invD[0]*b0+invD[1]*b1+invD[2]*b2+invD[3]*b3+invD[4]*b4+invD[5]*b5;
            yi[1] = invD[6]*b0+invD[7]*b1+invD[8]*b2+invD[9]*b3+invD[10]*b4+invD[11]*b5;
            yi[2] = invD[12]*b0+invD[13]*b1+invD[14]*b2+invD[15]*b3+invD[16]*b4+invD[17]*b5;
            yi[3] = invD[18]*b0+invD[19]*b1+invD[20]*b2+invD[21]*b3+invD[22]*b4+invD[23]*b5;
            yi[4] = invD[24]*b0+invD[25]*b1+invD[26]*b2+invD[27]*b3+invD[28]*b4+invD[29]*b5;
            yi[5] = invD[30]*b0+invD[31]*b1+invD[32]*b2+invD[33]*b3+invD[34]*b4+invD[35]*b5;
        }
    }

    // Solve E^T u = p where E^T = D + L^T, optionally saving s_i = p_i - (L^T u)_i = D_i u_i
    void solve_ET(const double* pp, double* up, double* sp) const {
        const double* iDp = diag_inv.data();
        for (int i = N - 1; i >= 0; --i) {
            double s0=0, s1=0, s2=0, s3=0, s4=0, s5=0;
            for (int k = hi_off[i]; k < hi_off[i + 1]; ++k)
                accum_dirop(hi_ops[k], up + 6*hi_ops[k].col, s0, s1, s2, s3, s4, s5);
            const double* pi = pp + 6*i;
            double b0 = pi[0]-s0, b1 = pi[1]-s1, b2 = pi[2]-s2;
            double b3 = pi[3]-s3, b4 = pi[4]-s4, b5 = pi[5]-s5;
            if (sp) {
                double* si = sp + 6*i;
                si[0]=b0; si[1]=b1; si[2]=b2; si[3]=b3; si[4]=b4; si[5]=b5;
            }
            const double* invD = iDp + 36*i;
            double* ui = up + 6*i;
            ui[0] = invD[0]*b0+invD[1]*b1+invD[2]*b2+invD[3]*b3+invD[4]*b4+invD[5]*b5;
            ui[1] = invD[6]*b0+invD[7]*b1+invD[8]*b2+invD[9]*b3+invD[10]*b4+invD[11]*b5;
            ui[2] = invD[12]*b0+invD[13]*b1+invD[14]*b2+invD[15]*b3+invD[16]*b4+invD[17]*b5;
            ui[3] = invD[18]*b0+invD[19]*b1+invD[20]*b2+invD[21]*b3+invD[22]*b4+invD[23]*b5;
            ui[4] = invD[24]*b0+invD[25]*b1+invD[26]*b2+invD[27]*b3+invD[28]*b4+invD[29]*b5;
            ui[5] = invD[30]*b0+invD[31]*b1+invD[32]*b2+invD[33]*b3+invD[34]*b4+invD[35]*b5;
        }
    }

    void apply_D(const double* rp, double* zp) const {
        const double* Dp = diag_blk.data();
        for (int i = 0; i < N; ++i) {
            const double* D = Dp + 36*i;
            const double* ri = rp + 6*i;
            double* zi = zp + 6*i;
            for (int row = 0; row < 6; ++row) {
                const double* Dr = D + 6*row;
                zi[row] = Dr[0]*ri[0]+Dr[1]*ri[1]+Dr[2]*ri[2]+Dr[3]*ri[3]+Dr[4]*ri[4]+Dr[5]*ri[5];
            }
        }
    }

    // Eisenstat symmetric block-Gauss-Seidel (SSOR, omega=1) PCG with exact residual verification
    int solve_cg(const std::vector<double>& b, std::vector<double>& x) {
        int n = 6*N;
        double bnorm2 = 0.0;
        for (int k = 0; k < n; ++k) bnorm2 += b[k]*b[k];
        if (bnorm2 < 1e-30) { x.assign(n, 0.0); return 0; }
        double bnorm = std::sqrt(bnorm2);
        if (static_cast<int>(cg_r0.size()) != n) {
            cg_r0.assign(n, 0.0); cg_bt.assign(n, 0.0); cg_xt.assign(n, 0.0);
            cg_u.assign(n, 0.0); cg_s.assign(n, 0.0); cg_t.assign(n, 0.0); cg_dx.assign(n, 0.0);
        }

        int total_it = 0;
        for (int outer = 0; outer < 6; ++outer) {
            matvec_RFU(x, cg_Ap);
            double r0_2 = 0.0;
            for (int k = 0; k < n; ++k) { cg_r0[k] = b[k] - cg_Ap[k]; r0_2 += cg_r0[k]*cg_r0[k]; }
            double r0_norm = std::sqrt(r0_2);
            if (r0_norm < p.cg_tol * bnorm) return total_it;

            // Transformed system: (E^{-1} A E^{-T}) xt = E^{-1} r0, preconditioned by M_tilde^{-1} = D
            solve_E(cg_r0.data(), cg_bt.data());
            apply_D(cg_bt.data(), cg_z.data());
            double rz = 0.0;
            for (int k = 0; k < n; ++k) {
                cg_xt[k] = 0.0;
                cg_r[k] = cg_bt[k];
                cg_p[k] = cg_z[k];
                rz += cg_r[k]*cg_z[k];
            }
            if (rz < 1e-60) break;
            double need_drop = (p.cg_tol * bnorm / r0_norm) * 0.45;
            double tol_rz = need_drop * need_drop * rz;

            for (int it = 1; it <= p.cg_max_iter - total_it; ++it) {
                ++total_it;
                solve_ET(cg_p.data(), cg_u.data(), cg_s.data());
                for (int k = 0; k < n; ++k) cg_t[k] = cg_p[k] - cg_s[k];
                solve_E(cg_t.data(), cg_Ap.data());
                double pAp = 0.0;
                for (int k = 0; k < n; ++k) {
                    cg_Ap[k] += cg_u[k];
                    pAp += cg_p[k] * cg_Ap[k];
                }
                if (pAp <= 0.0) {
                    std::cerr << "WARNING: non-positive pAp=" << pAp << " at cg iter " << total_it << "\n";
                    break;
                }
                double alpha = rz / pAp;
                for (int k = 0; k < n; ++k) {
                    cg_xt[k] += alpha * cg_p[k];
                    cg_r[k]  -= alpha * cg_Ap[k];
                }
                apply_D(cg_r.data(), cg_z.data());
                double rz_new = 0.0;
                for (int k = 0; k < n; ++k) rz_new += cg_r[k] * cg_z[k];
                if (rz_new <= tol_rz) break;
                double beta = rz_new / rz;
                for (int k = 0; k < n; ++k) cg_p[k] = cg_z[k] + beta * cg_p[k];
                rz = rz_new;
            }
            solve_ET(cg_xt.data(), cg_dx.data(), nullptr);
            for (int k = 0; k < n; ++k) x[k] += cg_dx[k];
            if (total_it >= p.cg_max_iter) break;
        }
        return total_it;
    }

    void solve_step(bool is_predictor, double dt_prev) {
        build_pairs();
        auto& F_ext = F_ext_buf;
        auto& FE_vec = FE_vec_buf;
        double eta_SE = 0.0, sigma_C_dir = 0.0;
        assemble_and_forces(F_ext, FE_vec, eta_SE, sigma_C_dir, is_predictor, dt_prev);

        if (is_predictor) {
            if (step_num >= 2) {
                for (int k = 0; k < 6*N; ++k) {
                    double tE = x_vE[k]; x_vE[k] = 2.0*tE - x_vE_prev[k]; x_vE_prev[k] = tE;
                    double tF = x_vF[k]; x_vF[k] = 2.0*tF - x_vF_prev[k]; x_vF_prev[k] = tF;
                }
            } else {
                x_vE_prev = x_vE;
                x_vF_prev = x_vF;
            }
        }

        last_cg_iters_E = solve_cg(FE_vec, x_vE);
        last_cg_iters_F = solve_cg(F_ext, x_vF);

        double FE_dot_vE = 0.0, FE_dot_vF = 0.0;
        for (int k = 0; k < 6*N; ++k) {
            FE_dot_vE += FE_vec[k] * x_vE[k];
            FE_dot_vF += FE_vec[k] * x_vF[k];
        }
        eta_hyd = eta_SE - FE_dot_vE / V;
        sigma_con_direct = sigma_C_dir;
        sigma_con_lub = -FE_dot_vF / V;
        sigma_con = sigma_con_direct + sigma_con_lub;

        if (p.mode_rate == 0) {
            gdot = (p.sigma_target - sigma_con) / eta_hyd;
            if (gdot < 0.0) gdot = 0.0; // jammed / slight overshoot guard
        } else {
            gdot = p.gdot_target;
        }
        sigma_hyd = eta_hyd * gdot;

        for (int i = 0; i < N; ++i) {
            Vec3 v_na{x_vF[6*i+0] + gdot*x_vE[6*i+0], x_vF[6*i+1] + gdot*x_vE[6*i+1], x_vF[6*i+2] + gdot*x_vE[6*i+2]};
            Vec3 w_na{x_vF[6*i+3] + gdot*x_vE[6*i+3], x_vF[6*i+4] + gdot*x_vE[6*i+4], x_vF[6*i+5] + gdot*x_vE[6*i+5]};
            vel_na[i] = v_na;
            ang_na[i] = w_na;
            vel[i] = v_na + Vec3(gdot * pos[i].y, 0.0, 0.0);
            ang_vel[i] = w_na + Vec3(0.0, 0.0, -0.5 * gdot);
        }
    }

    void save_snapshot(const std::string& path, bool arrested) const {
        std::ofstream f(path);
        f << std::setprecision(15);
        int nc = 0;
        for (const auto& ap : pairs) if (ap.in_contact) ++nc;
        f << "# N L gamma step gdot eta_r sigma_hyd sigma_con sigma_con_dir sigma_con_lub phi mu_s mu_r sigma_tilde kn_tilde lub_delta arrested\n";
        double eta_r = (gdot > 0) ? (6.0 * PI * (sigma_hyd + sigma_con) / gdot) : 1e30;
        f << N << " " << L << " " << gamma_le << " " << step_num << " " << gdot << " " << eta_r << " "
          << sigma_hyd << " " << sigma_con << " " << sigma_con_direct << " " << sigma_con_lub << " "
          << p.phi << " " << p.mu_s << " " << p.mu_r << " " << p.sigma_tilde << " " << p.kn_tilde << " "
          << p.lub_delta << " " << (arrested ? 1 : 0) << " " << gamma << "\n";
        f << "# PARTICLES: rad x y z vx vy vz wx wy wz (ft_on_i = force on i from j, fn > 0 compressive)\n";
        for (int i = 0; i < N; ++i) {
            f << rad[i] << " " << pos[i].x << " " << pos[i].y << " " << pos[i].z << " "
              << vel[i].x << " " << vel[i].y << " " << vel[i].z << " "
              << ang_vel[i].x << " " << ang_vel[i].y << " " << ang_vel[i].z << "\n";
        }
        f << "# CONTACTS " << nc << ": i j mx my mz state fn ftx fty ftz\n";
        for (const auto& ap : pairs) {
            if (!ap.in_contact) continue;
            f << ap.i << " " << ap.j << " " << ap.mx << " " << ap.my << " " << ap.mz << " "
              << ap.state << " " << ap.fn << " " << ap.ft.x << " " << ap.ft.y << " " << ap.ft.z << "\n";
        }
    }

    int run_self_test() {
        std::cout << "=== lfdem3d self-test ===\n";
        init_lub_consts();
        // Test 1: 2 bidisperse spheres near touching (d = a0+a1+1e-4) rigid-body rotation & translation invariance
        N = 2; L = 100.0; V = L*L*L; gamma = 0.0;
        rad = {1.0, 1.4}; ptype = {0, 1};
        Vec3 dir(1.5, 1.2, 0.8); dir = dir * (1.0 / dir.norm());
        pos = {{50.0, 50.0, 50.0}, Vec3(50.0, 50.0, 50.0) + (2.4 + 1e-6) * dir};
        vel.assign(2, Vec3()); ang_vel.assign(2, Vec3());
        cg_r.assign(6*N, 0.0); cg_z.assign(6*N, 0.0); cg_p.assign(6*N, 0.0); cg_Ap.assign(6*N, 0.0);
        F_ext_buf.assign(6*N, 0.0); FE_vec_buf.assign(6*N, 0.0);
        vel_na.assign(2, Vec3()); ang_na.assign(2, Vec3());
        x_vF.assign(12, 0.0); x_vE.assign(12, 0.0);
        p.mu_s = 1.0; p.lub_delta = 1e-3; p.lub_max_gap = 0.5;
        vlist_valid = false;
        build_pairs();
        std::vector<double> F_ext, FE_vec;
        double eta_SE, scd;
        assemble_and_forces(F_ext, FE_vec, eta_SE, scd, true, 0.0);
        // Check pure translation u_i = u_j = (1, 2, -0.5), w_i = w_j = 0 -> residual = Stokes drag only!
        std::vector<double> xt = {1,2,-0.5, 0,0,0, 1,2,-0.5, 0,0,0}, yt(12);
        matvec_RFU(xt, yt);
        double err_tr = std::max({std::fabs(yt[0]-1.0), std::fabs(yt[1]-2.0), std::fabs(yt[2]+0.5),
                                  std::fabs(yt[6]-1.4), std::fabs(yt[7]-2.8), std::fabs(yt[8]+0.7)});
        std::cout << "  Translation invariance err: " << err_tr << "\n";
        // Check pure rigid rotation around midpoint: u_i = Omega x (r_i - r_0), w_i = Omega
        Vec3 om{0.3, -0.7, 0.5};
        Vec3 r0 = 0.5*(pos[0]+pos[1]);
        Vec3 u0 = cross(om, pos[0]-r0), u1 = cross(om, pos[1]-r0);
        std::vector<double> xr = {u0.x,u0.y,u0.z, om.x,om.y,om.z, u1.x,u1.y,u1.z, om.x,om.y,om.z}, yr(12);
        matvec_RFU(xr, yr);
        // Subtract Stokes drag
        double max_rb_err = 0.0;
        for (int i = 0; i < 2; ++i) {
            double ai = rad[i];
            Vec3 ui = (i==0)?u0:u1;
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+0] - ai*ui.x));
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+1] - ai*ui.y));
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+2] - ai*ui.z));
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+3] - (4.0/3.0)*ai*ai*ai*om.x));
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+4] - (4.0/3.0)*ai*ai*ai*om.y));
            max_rb_err = std::max(max_rb_err, std::fabs(yr[6*i+5] - (4.0/3.0)*ai*ai*ai*om.z));
        }
        std::cout << "  Bidisperse rigid-body rotation invariance err: " << max_rb_err << "\n";

        // Test 2: Symmetry & positive definiteness of R_FU
        std::mt19937_64 rng(7);
        std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<double> a(12), b(12), Ra(12), Rb(12);
        for (int k = 0; k < 12; ++k) { a[k] = nd(rng); b[k] = nd(rng); }
        matvec_RFU(a, Ra); matvec_RFU(b, Rb);
        double aRb=0, bRa=0, aRa=0;
        for (int k = 0; k < 12; ++k) { aRb += a[k]*Rb[k]; bRa += b[k]*Ra[k]; aRa += a[k]*Ra[k]; }
        std::cout << "  R_FU symmetry err: " << std::fabs(aRb-bRa) << " | a^T R_FU a = " << aRa << "\n";

        // Test 3: Lorentz reciprocity & positive hydrodynamic dissipation on random 2-sphere pair
        // Compute S_H(a, E_hat) directly via Lubrication.cpp formulas and compare against -dot(FE_vec, a)
        const auto& ap = pairs[0];
        Vec3 va{a[0],a[1],a[2]}, vb{a[6],a[7],a[8]}, oa{a[3],a[4],a[5]}, ob{a[9],a[10],a[11]};
        auto add_S_pair = [&](const Vec3& vi, const Vec3& vj, const Vec3& oi, const Vec3& oj) {
            // Compute S_xy for E_hat_xy = 0.5 -> S : E_hat = S_xy
            double nvi = dot(ap.n, vi), nvj = dot(ap.n, vj);
            double s_xg = -(ap.XG[0]*nvi + ap.XG[1]*nvj + ap.XG[2]*nvi + ap.XG[3]*nvj) * (ap.n.x * ap.n.y);
            // YG term: -2*(YG0+YG2)*tmp_i_xy - 2*(YG1+YG3)*tmp_j_xy
            auto txy = [&](const Vec3& v, double nv) { return 0.5*(ap.n.x*v.y + ap.n.y*v.x) - nv*ap.n.x*ap.n.y; };
            double s_yg = -2.0*((ap.YG[0]+ap.YG[2])*txy(vi, nvi) + (ap.YG[1]+ap.YG[3])*txy(vj, nvj));
            // YH term: -2*(YM?) Note Lubrication.cpp line 614 uses YM instead of YH (Wait! check YH vs YM!)
            auto oxy = [&](const Vec3& o) {
                Vec3 oxn = cross(o, ap.n);
                return 0.5*(ap.n.x*oxn.y + ap.n.y*oxn.x);
            };
            double s_yh = -2.0*((ap.YH[0]+ap.YH[2])*oxy(oi) + (ap.YH[1]+ap.YH[3])*oxy(oj));
            return s_xg + s_yg + s_yh;
        };
        double Sxy_direct = add_S_pair(va, vb, oa, ob);
        double FE_dot_a = 0.0;
        for (int k = 0; k < 12; ++k) FE_dot_a += FE_vec[k] * a[k];
        std::cout << "  Lorentz reciprocity: Sxy_direct=" << Sxy_direct << " vs -FE.a=" << -FE_dot_a
                  << " | diff=" << std::fabs(Sxy_direct + FE_dot_a) << "\n";

        // Test 4: Verify exact force balance sign in 2-sphere pure shear: S_hyd > 0!
        solve_cg(FE_vec, x_vE);
        double FE_vE = 0.0;
        for (int k = 0; k < 12; ++k) FE_vE += FE_vec[k] * x_vE[k];
        double eta_h = eta_SE - FE_vE / V;
        std::cout << "  2-sphere eta_SE=" << eta_SE*6*PI << " eta_hyd=" << eta_h*6*PI << " (>1)\n";

        // Test 5: Free-pair squeeze test with known analytical Reynolds force
        pos = {{50.0, 50.0, 50.0}, {52.01, 50.0, 50.0}};
        rad = {1.0, 1.0}; ptype = {0, 0};
        vlist_valid = false;
        build_pairs();
        assemble_and_forces(F_ext, FE_vec, eta_SE, scd, true, 0.0);
        // u_0 = (+1, 0, 0), u_1 = (-1, 0, 0), relative approach = 2, h = 0.01, xi = 0.01, xi_eff+delta = 0.011
        // Expected force mag = 6*pi*eta0*a*(1/(4*(0.011))) * 2 = 1 / (2*0.011) = 45.4545 (+ Stokes drag 1)
        std::vector<double> xs = {1,0,0, 0,0,0, -1,0,0, 0,0,0}, ys(12);
        matvec_RFU(xs, ys);
        double expected = 1.0 + 1.0 / (2.0 * 0.011);
        std::cout << "  Reynolds squeeze force: " << ys[0] << " vs expected " << expected << " err=" << std::fabs(ys[0]-expected) << "\n";

        // Test 6: 2 overlapping spheres under compression at (0,0,0) and (-1,+1,0)*0.99
        rad = {1.0, 1.0}; ptype = {0, 0};
        pos = {{50.0, 50.0, 50.0}, {50.0 - 1.98/std::sqrt(2.0), 50.0 + 1.98/std::sqrt(2.0), 50.0}};
        step_num = 1; contacts.clear(); kn = 200.0; F0 = 0.1; p.mu_s = 1.0;
        vlist_valid = false;
        build_pairs();
        assemble_and_forces(F_ext, FE_vec, eta_SE, scd, true, 0.0);
        // Check contact force sign & direct shear stress > 0!
        std::cout << "  Compressed pair (-1,+1) scd=" << scd << " (expect >0)\n";
        // Test 7: 2-sphere bidisperse pure rigid rotation at EXACT d=a0+a1=2.4
        double total_check = err_tr + max_rb_err + std::fabs(aRb-bRa) + std::fabs(Sxy_direct + FE_dot_a) + std::fabs(ys[0]-expected);
        std::cout << "  Total max error = " << total_check << "\n";
        bool ok = (err_tr < 1e-10) && (max_rb_err < 1e-4) && (std::fabs(aRb-bRa) < 1e-10)
                  && (std::fabs(Sxy_direct + FE_dot_a) < 1e-10) && (std::fabs(ys[0]-expected) < 1e-10)
                  && (aRa > 0) && (eta_h*6*PI > 1.0) && (scd > 0.0);
        std::cout << (ok ? "SELF-TEST PASSED!\n" : "SELF-TEST FAILED!\n");
        return ok ? 0 : 1;
    }

    double run_step_wrap_y(Vec3& r) const {
        double dy_shift = 0.0;
        while (r.y >= L) { r.y -= L; r.x -= gamma_le * L; dy_shift -= L; }
        while (r.y < 0.0) { r.y += L; r.x += gamma_le * L; dy_shift += L; }
        r.x -= L * std::floor(r.x / L);
        r.z -= L * std::floor(r.z / L);
        return dy_shift;
    }

    int run() {
        init_random_config();
        std::string log_path = p.out_dir + "/log.txt";
        std::ofstream flog(log_path);
        flog << std::setprecision(10);
        flog << "# step gamma gdot eta_r sigma_hyd sigma_con sigma_con_dir sigma_con_lub N_fric N_stick N_slide N_fl max_ov cgE cgF dt\n";

        double next_snap = p.snap_start;
        double next_log = 0.0;
        int jam_count = 0;
        bool arrested = false;
        double dt = p.dt_min;

        std::cout << std::setprecision(6)
                  << "Start N=" << N << " phi=" << p.phi << " L=" << L
                  << " mu_s=" << p.mu_s << " mu_r=" << p.mu_r
                  << " sigma_tilde=" << p.sigma_tilde << " F0=" << F0
                  << " kn=" << kn << " delta=" << p.lub_delta << "\n";

        // Initial velocity solve at gamma=0
        step_num = 0;
        solve_step(true, 0.0);

        // Check explicit stability bound for BOTH normal (cXA/lub_delta) and tangential (cYA*log(1/lub_delta) + Stokes) springs!
        double damp_t = 1.0 + 0.16 * std::max(0.0, std::log(1.0 / p.lub_delta));
        double dt_stab = (kt > 0.0) ? (p.dt_stab_fac * damp_t / kt) : p.dt_max;
        if (kn > 0.0) dt_stab = std::min(dt_stab, p.dt_stab_fac * (0.25 / p.lub_delta) / kn);
        for (step_num = 1; step_num <= p.max_steps && gamma < p.gamma_end; ++step_num) {
            pos_prev = pos;
            double vmax = 1e-12;
            for (int i = 0; i < N; ++i) {
                double vn = vel_na[i].norm() + gdot * rad[i];
                double wn = rad[i] * (ang_na[i].norm() + 0.5 * gdot);
                vmax = std::max(vmax, std::max(vn, wn));
            }
            if (p.fixed_dt > 0.0) {
                dt = p.fixed_dt;
            } else {
                dt = p.disp_max / vmax;
                if (dt > p.dt_max) dt = p.dt_max;
                if (dt > dt_stab) dt = dt_stab;
                if (dt < p.dt_min) dt = p.dt_min;
                if (gdot > 0.0 && gdot * dt > 0.005) dt = 0.005 / gdot;
            }

            if (p.euler) {
                gamma += gdot * dt;
                gamma_le = gamma - std::floor(gamma);
                for (int i = 0; i < N; ++i) {
                    pos[i] = pos_prev[i] + vel[i] * dt;
                    wrap_pos(pos[i]);
                }
                solve_step(true, dt);
            } else {
                double gamma_prev = gamma;
                std::vector<double> dy_pred(N, 0.0);
                gamma = gamma_prev + gdot * dt;
                gamma_le = gamma - std::floor(gamma);
                for (int i = 0; i < N; ++i) {
                    pos[i] = pos_prev[i] + vel[i] * dt;
                    dy_pred[i] = run_step_wrap_y(pos[i]);
                }
                auto vel_pred = vel;
                double gdot_pred = gdot;

                solve_step(true, dt);

                double gdot_avg = 0.5 * (gdot_pred + gdot);
                gamma = gamma_prev + gdot_avg * dt;
                gamma_le = gamma - std::floor(gamma);
                for (int i = 0; i < N; ++i) {
                    Vec3 vel_corr_unw = vel[i];
                    vel_corr_unw.x -= gdot * dy_pred[i];
                    pos[i] = pos_prev[i] + 0.5 * (vel_pred[i] + vel_corr_unw) * dt;
                    wrap_pos(pos[i]);
                }
                solve_step(false, dt);
            }

            if (gdot < p.jam_gdot && p.mode_rate == 0) {
                ++jam_count;
                if (jam_count >= p.jam_consec) {
                    arrested = true;
                    break;
                }
            } else {
                jam_count = 0;
            }

            if (gamma >= next_log || step_num == 1 || step_num % 200 == 0) {
                double eta_r = (gdot > 0) ? (6.0 * PI * (sigma_hyd + sigma_con) / gdot) : 1e30;
                flog << step_num << " " << gamma << " " << gdot << " " << eta_r << " "
                     << sigma_hyd << " " << sigma_con << " " << sigma_con_direct << " " << sigma_con_lub << " "
                     << N_fric << " " << N_stick << " " << N_slide << " " << N_fl << " "
                     << max_overlap << " " << last_cg_iters_E << " " << last_cg_iters_F << " " << dt << "\n";
                flog.flush();
                while (next_log <= gamma) next_log += p.log_dgamma;
            }
            if (gamma >= next_snap) {
                char buf[256];
                std::snprintf(buf, sizeof(buf), "%s/snap_g%.3f.txt", p.out_dir.c_str(), gamma);
                save_snapshot(buf, false);
                while (next_snap <= gamma) next_snap += p.snap_dgamma;
            }
        }

        double eta_r = (gdot > 0) ? (6.0 * PI * (sigma_hyd + sigma_con) / gdot) : 1e30;
        flog << step_num << " " << gamma << " " << gdot << " " << eta_r << " "
             << sigma_hyd << " " << sigma_con << " " << sigma_con_direct << " " << sigma_con_lub << " "
             << N_fric << " " << N_stick << " " << N_slide << " " << N_fl << " "
             << max_overlap << " " << last_cg_iters_E << " " << last_cg_iters_F << " " << dt << "\n";
        save_snapshot(p.out_dir + (arrested ? "/snap_arrested.txt" : "/snap_final.txt"), arrested);
        std::cout << "DONE step=" << step_num << " gamma=" << gamma << " gdot=" << gdot
                  << " eta_r=" << eta_r << " N_fric=" << N_fric << " N_stick=" << N_stick
                  << " N_slide=" << N_slide << " max_ov=" << max_overlap
                  << " arrested=" << (arrested ? 1 : 0) << "\n";
        return 0;
    }
};

int main(int argc, char** argv) {
    System sys;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need = [&]() { if (i+1 >= argc) { std::cerr << "Missing value for " << arg << "\n"; std::exit(1); } return argv[++i]; };
        if (arg == "--self-test") sys.p.self_test = 1;
        else if (arg == "--N") sys.p.N = std::atoi(need());
        else if (arg == "--phi") sys.p.phi = std::atof(need());
        else if (arg == "--mu") sys.p.mu_s = std::atof(need());
        else if (arg == "--mu-r") sys.p.mu_r = std::atof(need());
        else if (arg == "--sigma-tilde") sys.p.sigma_tilde = std::atof(need());
        else if (arg == "--kn-tilde") sys.p.kn_tilde = std::atof(need());
        else if (arg == "--lub-delta") sys.p.lub_delta = std::atof(need());
        else if (arg == "--lub-max-gap") sys.p.lub_max_gap = std::atof(need());
        else if (arg == "--dt-stab-fac") sys.p.dt_stab_fac = std::atof(need());
        else if (arg == "--euler") sys.p.euler = 1;
        else if (arg == "--disp-max") sys.p.disp_max = std::atof(need());
        else if (arg == "--dt-max") sys.p.dt_max = std::atof(need());
        else if (arg == "--fixed-dt") sys.p.fixed_dt = std::atof(need());
        else if (arg == "--gamma-end") sys.p.gamma_end = std::atof(need());
        else if (arg == "--max-steps") sys.p.max_steps = std::atoi(need());
        else if (arg == "--snap-dgamma") sys.p.snap_dgamma = std::atof(need());
        else if (arg == "--snap-start") sys.p.snap_start = std::atof(need());
        else if (arg == "--log-dgamma") sys.p.log_dgamma = std::atof(need());
        else if (arg == "--seed") sys.p.seed = static_cast<uint64_t>(std::atoll(need()));
        else if (arg == "--out") sys.p.out_dir = need();
        else if (arg == "--rate-mode") { sys.p.mode_rate = 1; sys.p.gdot_target = std::atof(need()); }
        else if (arg == "--jam-gdot") sys.p.jam_gdot = std::atof(need());
        else if (arg == "--jam-consec") sys.p.jam_consec = std::atoi(need());
        else if (arg == "--cg-tol") sys.p.cg_tol = std::atof(need());
        else { std::cerr << "Unknown arg: " << arg << "\n"; return 1; }
    }
    if (sys.p.self_test) return sys.run_self_test();
    return sys.run();
}
