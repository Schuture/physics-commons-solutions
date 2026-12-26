// Solver 1: 2D Cylindrical (r, z) Exact Axisymmetric SU(3)_C Cartan + U(1)_em + U(1)_B GL Solver
// Exact consistent truncation of the full 3D SU(3)_C x U(1)_em Yang-Mills-Higgs GL equations
// for diagonal diquark Phi = diag(f1 e^{i n1 th}, f2 e^{i n2 th}, f3 e^{i n3 th}),
// dibaryon phi0 = f0 e^{i n0 th}, and optional proton Cooper pair phip = fp e^{i np th}.
//
// Free energy (in units where xi_Phi = 1, m1 = 1, v_Phi = 1 without eps):
//   F = 2*pi * int_0^R r dr int_{-Lz}^{Lz} dz [
//         (kappa_C(z)/(2 g_s^2)) ( (d_r a3/r)^2 + (d_z a3/r)^2 + (d_r a8/r)^2 + (d_z a8/r)^2 )
//       + (1/(2 e^2)) ( (d_r aem/r)^2 + (d_z aem/r)^2 )
//       + K_Phi sum_{c=1}^3 ( (d_r f_c)^2 + (d_z f_c)^2 + (q_c / r)^2 f_c^2 )
//       + K_0 ( (d_r f0)^2 + (d_z f0)^2 + (n0 / r)^2 f0^2 )
//       + K_p ( (d_r fp)^2 + (d_z fp)^2 + ((np - 2 aem)/r)^2 fp^2 )
//       + V(f1, f2, f3, f0, fp; z) ]
//
// where:
//   t8 = diag(2,-1,-1)/(2 sqrt(3)), t3 = diag(0,1,-1)/2, QF = diag(2/3,-1/3,-1/3) = (2/sqrt(3)) t8
//   q_c = n_c + t3_c * a3 + t8_c * a8 + QF_c * aem    (note a3 = g_s r A_th^3, a8 = g_s r A_th^8, aem = e r A_th^em)
//   V = mPhi2(z) S2 + lam1 S2^2 + lam2 S4 + m02(z) f0^2 + lam0 f0^4 - 2 eps f0 f1 f2 f3
//       + mp2(z) fp^2 + lamp fp^4 + eps_s (f1^2 + f2^2) + eps_I (f1^2 - f2^2) - V_shift(z)
//   S2 = f1^2 + f2^2 + f3^2, S4 = f1^4 + f2^4 + f3^4.
//
// Optimization: limited-memory BFGS (L-BFGS) with exact analytic gradient of the discretized energy!
// Compile: g++ -O3 -std=c++17 -o gl_cyl gl_cyl.cpp

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>

struct Params {
    int Nr = 96;
    int Nz = 96;
    double R = 20.0;
    double Lz = 20.0;
    double w = 1.0;        // interface half-width in tanh(z/w)
    double gs = 1.5;       // SU(3)_C gauge coupling
    double e = 0.0;        // U(1)_em gauge coupling (0 disables EM)
    double KPhi = 1.0;
    double K0 = 1.0;
    double Kp = 1.0;
    double lam1 = 0.5;
    double lam2 = 0.5;
    double lam0 = 0.5;
    double lamp = 0.5;
    double eps = 0.5;      // -2 eps f0 f1 f2 f3 locking term
    double eps_s = 0.0;    // strange quark mass breaking on f1^2 + f2^2
    double eps_I = 0.0;    // isospin breaking on f1^2 - f2^2
    double mPhi2_H = 1.0;  // hadronic mPhi^2 (z -> -inf)
    double mPhi2_Q = -1.0; // CFL mPhi^2 (z -> +inf)
    double m02_H = -1.0;   // hadronic m0^2
    double m02_Q = 0.5;    // CFL m0^2 (induced by eps if > 0; or < 0 if matched)
    double mp2_H = 1.0;    // proton pair m_p^2 (>0 disables proton SC)
    double mp2_Q = 2.0;    // CFL proton pair m_p^2
    double kappa_H = 1.0;  // color dielectric kappa_C in hadronic side
    int use_em = 0;        // 1 if EM gauge field aem is dynamical
    int use_p = 0;         // 1 if proton condensate fp is dynamical
    int bc_had = 0;        // 0 = Dirichlet (a3=a8=0 at z=-Lz, color-flux excluded), 1 = Neumann (d_z a=0 at z=-Lz), 2 = step-excluded (kappa_H=1, huge mass in z<0? No, Dirichlet wall at z=0: flag bc_had=2 sets a3=a8=0 for z<=0!)
    int bc_cfl = 1;        // 0 = Dirichlet asymptotic vortex profile at z=+Lz, 1 = Neumann d_z=0 at z=+Lz
    int n1 = 1, n2 = 0, n3 = 0, n0 = 1, np = 0;
    int max_iter = 4000;
    double gtol = 1e-7;
    std::string mode = "vortex"; // "ref" (no vortex), "vortex"
    std::string out_prefix = "";
    int match_rhos = 0;    // 1 to auto-adjust m02_H so bulk rho_s(H) == rho_s(Q)
};

static const double T3[3] = {0.0, 0.5, -0.5};
static const double T8[3] = {2.0 / (2.0 * std::sqrt(3.0)), -1.0 / (2.0 * std::sqrt(3.0)), -1.0 / (2.0 * std::sqrt(3.0))};
static const double QF[3] = {2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0};
static const double PI = 3.14159265358979323846;

inline double s_prof(double z, double w) {
    if (w <= 1e-6) return (z >= 0.0) ? 1.0 : 0.0;
    return 0.5 * (1.0 + std::tanh(z / w));
}

// Find bulk homogeneous minimum (f1,f2,f3,f0,fp) at given z (with 0^2 for disabled fields)
void solve_bulk_min(const Params& p, double s, double& f1, double& f2, double& f3, double& f0, double& fp) {
    double mP = p.mPhi2_H + (p.mPhi2_Q - p.mPhi2_H) * s;
    double m0 = p.m02_H + (p.m02_Q - p.m02_H) * s;
    double mp = p.mp2_H + (p.mp2_Q - p.mp2_H) * s;
    // Start from reasonable guesses and run damped Newton / coordinate descent
    auto pot = [&](double a, double b, double c, double d, double g) {
        double S2 = a*a + b*b + c*c;
        double S4 = a*a*a*a + b*b*b*b + c*c*c*c;
        return mP * S2 + p.lam1 * S2*S2 + p.lam2 * S4 + m0 * d*d + p.lam0 * d*d*d*d
             - 2.0 * p.eps * d * a * b * c
             + (p.use_p ? (mp * g*g + p.lamp * g*g*g*g) : 0.0)
             + (p.eps_s * (a*a + b*b) + p.eps_I * (a*a - b*b)) * s;
    };
    double bestV = 1e100;
    double ba = 0, bb = 0, bc = 0, bd = 0, bg = 0;
    // Try hadronic seed and CFL seed
    double seeds[2][4] = {{0.0, 0.0, 0.0, std::sqrt(std::max(0.0, -m0 / (2.0*p.lam0)))},
                          {0.8, 0.8, 0.8, 0.4}};
    for (int sd = 0; sd < 2; ++sd) {
        double a = seeds[sd][0], b = seeds[sd][1], c = seeds[sd][2], d = seeds[sd][3];
        double g = (p.use_p && mp < 0.0) ? std::sqrt(-mp / (2.0 * p.lamp)) : 0.0;
        double step = 0.05;
        for (int it = 0; it < 2000; ++it) {
            double S2 = a*a + b*b + c*c;
            double es = p.eps_s * s, eI = p.eps_I * s;
            double ga = 2*(mP + es + eI)*a + 4*p.lam1*S2*a + 4*p.lam2*a*a*a - 2*p.eps*d*b*c;
            double gb = 2*(mP + es - eI)*b + 4*p.lam1*S2*b + 4*p.lam2*b*b*b - 2*p.eps*d*a*c;
            double gc = 2*mP*c + 4*p.lam1*S2*c + 4*p.lam2*c*c*c - 2*p.eps*d*a*b;
            double gd = 2*m0*d + 4*p.lam0*d*d*d - 2*p.eps*a*b*c;
            double na = std::max(0.0, a - step*ga);
            double nb = std::max(0.0, b - step*gb);
            double nc = std::max(0.0, c - step*gc);
            double nd = std::max(0.0, d - step*gd);
            if (pot(na,nb,nc,nd,g) < pot(a,b,c,d,g)) {
                a=na; b=nb; c=nc; d=nd;
                step = std::min(0.15, step * 1.05);
            } else {
                step *= 0.5;
                if (step < 1e-14) break;
            }
        }
        double v = pot(a,b,c,d,g);
        if (v < bestV) { bestV = v; ba=a; bb=b; bc=c; bd=d; bg=g; }
    }
    f1=ba; f2=bb; f3=bc; f0=bd; fp=bg;
}

// Solve 1D radial vortex profile (for top CFL BC or bottom hadronic BC)
void solve_1d_vortex(const Params& p, double s, int n1, int n2, int n3, int n0, int np,
                     const std::vector<double>& rgrid,
                     std::vector<double>& f1, std::vector<double>& f2, std::vector<double>& f3,
                     std::vector<double>& f0, std::vector<double>& fp,
                     std::vector<double>& a3, std::vector<double>& a8, std::vector<double>& aem) {
    int Nr = (int)rgrid.size();
    double dr = rgrid[1] - rgrid[0];
    double v1,v2,v3,v0,vp;
    solve_bulk_min(p, s, v1,v2,v3,v0,vp);
    double mP = p.mPhi2_H + (p.mPhi2_Q - p.mPhi2_H) * s;
    double m0 = p.m02_H + (p.m02_Q - p.m02_H) * s;
    double mp = p.mp2_H + (p.mp2_Q - p.mp2_H) * s;
    double kap = p.kappa_H + (1.0 - p.kappa_H) * s;
    double es = p.eps_s * s, eI = p.eps_I * s;

    // Asymptotic gauge fields at r -> inf
    double a3_inf = 0.0, a8_inf = 0.0, aem_inf = 0.0;
    bool has_cfl = (v1 + v2 + v3) > 1e-4;
    bool has_p = p.use_p && (vp > 1e-4);
    if (has_cfl && !has_p) {
        double nb = (n1 + n2 + n3) / 3.0;
        double e1 = n1 - nb, e2 = n2 - nb, e3 = n3 - nb;
        a3_inf = -(e2 - e3); // since t3=(0,1/2,-1/2), a3*t3 = (0, -(e2-e3)/2, +(e2-e3)/2)
        double a8_star = -std::sqrt(3.0) * e1; // t8=(1/sqrt(3),-1/(2sqrt3),-1/(2sqrt3))
        if (p.use_em) {
            double gM2 = p.e*p.e + 0.75*p.gs*p.gs;
            // g_s t8 A8 + e QF Aem = gM AM QF => a8 = cosQ^2 a8_star, aem = sinQ^2 * (a8_star * sqrt(3)/2)
            double cos2 = 0.75*p.gs*p.gs / gM2;
            double sin2 = p.e*p.e / gM2;
            a8_inf = cos2 * a8_star;
            aem_inf = sin2 * (0.5*std::sqrt(3.0) * a8_star);
        } else {
            a8_inf = a8_star;
        }
    } else if (has_p && !has_cfl) {
        aem_inf = 0.5 * np;
    }

    // Number of variables: 8 arrays * (Nr-1) interior? Keep full vector and mask fixed entries
    int nvar = 8;
    int N = nvar * Nr;
    std::vector<double> x(N, 0.0), g(N, 0.0);
    auto idx = [&](int v, int i) { return v * Nr + i; };
    for (int i = 0; i < Nr; ++i) {
        double r = rgrid[i];
        double th = std::tanh(r / 1.2);
        x[idx(0,i)] = (n1 == 0) ? v1 : v1 * th;
        x[idx(1,i)] = (n2 == 0) ? v2 : v2 * th;
        x[idx(2,i)] = (n3 == 0) ? v3 : v3 * th;
        x[idx(3,i)] = (n0 == 0) ? v0 : v0 * th;
        x[idx(4,i)] = (np == 0) ? vp : vp * th;
        double tg = 1.0 - std::exp(-r*r / 4.0);
        x[idx(5,i)] = a3_inf * tg;
        x[idx(6,i)] = a8_inf * tg;
        x[idx(7,i)] = aem_inf * tg;
    }
    if (n1 != 0) x[idx(0,0)] = 0.0;
    if (n2 != 0) x[idx(1,0)] = 0.0;
    if (n3 != 0) x[idx(2,0)] = 0.0;
    if (n0 != 0) x[idx(3,0)] = 0.0;
    if (np != 0) x[idx(4,0)] = 0.0;
    x[idx(5,0)] = 0.0; x[idx(6,0)] = 0.0; x[idx(7,0)] = 0.0;

    // 1D energy per unit z (divided by 2*pi) on half-cell staggered r? Use node-based r_i = (i + 0.5)*dr!
    auto eval = [&](const std::vector<double>& y, std::vector<double>& gr) {
        gr.assign(N, 0.0);
        double E = 0.0;
        // Potential + azimuthal kinetic at nodes i = 0..Nr-1
        for (int i = 0; i < Nr; ++i) {
            double r = rgrid[i];
            double wt = r * dr;
            double c1 = y[idx(0,i)], c2 = y[idx(1,i)], c3 = y[idx(2,i)];
            double c0 = y[idx(3,i)], cp = p.use_p ? y[idx(4,i)] : 0.0;
            double A3 = y[idx(5,i)], A8 = y[idx(6,i)], Ae = p.use_em ? y[idx(7,i)] : 0.0;
            double S2 = c1*c1 + c2*c2 + c3*c3;
            double S4 = c1*c1*c1*c1 + c2*c2*c2*c2 + c3*c3*c3*c3;
            double V = mP*S2 + p.lam1*S2*S2 + p.lam2*S4 + m0*c0*c0 + p.lam0*c0*c0*c0*c0
                     - 2.0*p.eps*c0*c1*c2*c3 + es*(c1*c1 + c2*c2) + eI*(c1*c1 - c2*c2);
            if (p.use_p) V += mp*cp*cp + p.lamp*cp*cp*cp*cp;
            double cc[3] = {c1, c2, c3};
            int nn[3] = {n1, n2, n3};
            double az = 0.0;
            double invr2 = 1.0 / (r * r);
            for (int c = 0; c < 3; ++c) {
                double qc = nn[c] + T3[c]*A3 + T8[c]*A8 + (p.use_em ? QF[c]*Ae : 0.0);
                az += p.KPhi * qc*qc * invr2 * cc[c]*cc[c];
                double dqc = 2.0 * p.KPhi * qc * invr2 * cc[c]*cc[c] * wt;
                gr[idx(5,i)] += dqc * T3[c];
                gr[idx(6,i)] += dqc * T8[c];
                if (p.use_em) gr[idx(7,i)] += dqc * QF[c];
                gr[idx(c,i)] += 2.0 * p.KPhi * qc*qc * invr2 * cc[c] * wt;
            }
            az += p.K0 * (double)(n0*n0) * invr2 * c0*c0;
            gr[idx(3,i)] += 2.0 * p.K0 * (double)(n0*n0) * invr2 * c0 * wt;
            if (p.use_p) {
                double qp = np - 2.0 * Ae;
                az += p.Kp * qp*qp * invr2 * cp*cp;
                gr[idx(4,i)] += 2.0 * p.Kp * qp*qp * invr2 * cp * wt;
                gr[idx(7,i)] += -4.0 * p.Kp * qp * invr2 * cp*cp * wt;
            }
            E += (V + az) * wt;
            gr[idx(0,i)] += (2*(mP+es+eI)*c1 + 4*p.lam1*S2*c1 + 4*p.lam2*c1*c1*c1 - 2*p.eps*c0*c2*c3) * wt;
            gr[idx(1,i)] += (2*(mP+es-eI)*c2 + 4*p.lam1*S2*c2 + 4*p.lam2*c2*c2*c2 - 2*p.eps*c0*c1*c3) * wt;
            gr[idx(2,i)] += (2*mP*c3 + 4*p.lam1*S2*c3 + 4*p.lam2*c3*c3*c3 - 2*p.eps*c0*c1*c2) * wt;
            gr[idx(3,i)] += (2*m0*c0 + 4*p.lam0*c0*c0*c0 - 2*p.eps*c1*c2*c3) * wt;
            if (p.use_p) gr[idx(4,i)] += (2*mp*cp + 4*p.lamp*cp*cp*cp) * wt;
        }
        // Radial derivative terms at midpoints i+1/2
        for (int i = 0; i < Nr - 1; ++i) {
            double rm = 0.5 * (rgrid[i] + rgrid[i+1]);
            double wm = rm * dr;
            double invdr2 = 1.0 / (dr * dr);
            for (int c = 0; c < 3; ++c) {
                double df = y[idx(c,i+1)] - y[idx(c,i)];
                E += p.KPhi * df*df * invdr2 * wm;
                double d = 2.0 * p.KPhi * df * invdr2 * wm;
                gr[idx(c,i+1)] += d; gr[idx(c,i)] -= d;
            }
            {
                double df = y[idx(3,i+1)] - y[idx(3,i)];
                E += p.K0 * df*df * invdr2 * wm;
                double d = 2.0 * p.K0 * df * invdr2 * wm;
                gr[idx(3,i+1)] += d; gr[idx(3,i)] -= d;
            }
            if (p.use_p) {
                double df = y[idx(4,i+1)] - y[idx(4,i)];
                E += p.Kp * df*df * invdr2 * wm;
                double d = 2.0 * p.Kp * df * invdr2 * wm;
                gr[idx(4,i+1)] += d; gr[idx(4,i)] -= d;
            }
            double cg = kap / (2.0 * p.gs * p.gs * rm * rm);
            for (int v = 5; v <= 6; ++v) {
                double df = y[idx(v,i+1)] - y[idx(v,i)];
                E += cg * df*df * invdr2 * wm;
                double d = 2.0 * cg * df * invdr2 * wm;
                gr[idx(v,i+1)] += d; gr[idx(v,i)] -= d;
            }
            if (p.use_em) {
                double ce = 1.0 / (2.0 * p.e * p.e * rm * rm);
                double df = y[idx(7,i+1)] - y[idx(7,i)];
                E += ce * df*df * invdr2 * wm;
                double d = 2.0 * ce * df * invdr2 * wm;
                gr[idx(7,i+1)] += d; gr[idx(7,i)] -= d;
            }
        }
        // Boundary condition at r = 0 (first cell rgrid[0] = 0.5*dr): flux from 0 to rgrid[0]
        // Regularity: a(0)=0, so da/dr ~ a(r0)/r0 => B_z ~ a(r0)/r0^2, contribute 0.5 * a(r0)^2 / r0^2 * (r0/2) * (r0)
        // Actually exact midpoint integral from 0 to r0 of r (1/(2g^2))(da/dr / r)^2 dr with a(r)=a0 (r/r0)^2:
        // da/dr = 2 a0 r / r0^2 => (da/dr / r)^2 = 4 a0^2 / r0^4 => int_0^{r0} r dr = r0^2/2 => 2 a0^2 / r0^2!
        {
            double r0 = rgrid[0];
            double cg0 = kap / (p.gs * p.gs * r0 * r0);
            for (int v = 5; v <= 6; ++v) {
                double a = y[idx(v,0)];
                E += cg0 * a * a;
                gr[idx(v,0)] += 2.0 * cg0 * a;
            }
            if (p.use_em) {
                double ce0 = 1.0 / (p.e * p.e * r0 * r0);
                double a = y[idx(7,0)];
                E += ce0 * a * a;
                gr[idx(7,0)] += 2.0 * ce0 * a;
            }
            // Scalar winding cores: f(r) ~ f0 (r/r0) => int_0^{r0} r dr [(df/dr)^2 + (n^2/r^2) f^2] = 2 * (f0/r0)^2 * (r0^2/2) = f0^2
            // At node r0 = 0.5*dr, wait: the azimuthal term at node r0 already gave n^2 f0^2/r0^2 * r0 * dr = 2 n^2 f0^2!
            // So just add radial half-cell (f0 - 0)^2 / (r0) * (r0/2) = 0.5 f0^2 if winding != 0:
            int nn[5] = {n1, n2, n3, n0, np};
            double kk[5] = {p.KPhi, p.KPhi, p.KPhi, p.K0, p.use_p ? p.Kp : 0.0};
            for (int v = 0; v < 5; ++v) {
                if (nn[v] != 0 && kk[v] > 0.0) {
                    E += kk[v] * 0.5 * y[idx(v,0)] * y[idx(v,0)];
                    gr[idx(v,0)] += kk[v] * y[idx(v,0)];
                }
            }
        }
        // Fix outer boundary values to exact bulk/asymptotic (or Neumann for a_inf? Fix scalars to bulk, Neumann/Dirichlet for gauge!)
        gr[idx(0, Nr-1)] = 0.0; gr[idx(1, Nr-1)] = 0.0; gr[idx(2, Nr-1)] = 0.0;
        gr[idx(3, Nr-1)] = 0.0; gr[idx(4, Nr-1)] = 0.0;
        if (!p.use_p) for (int i = 0; i < Nr; ++i) gr[idx(4,i)] = 0.0;
        if (!p.use_em) for (int i = 0; i < Nr; ++i) gr[idx(7,i)] = 0.0;
        return E;
    };

    // Pin outer boundary scalars to exact bulk min and gauge fields to a_inf
    x[idx(0,Nr-1)] = v1; x[idx(1,Nr-1)] = v2; x[idx(2,Nr-1)] = v3; x[idx(3,Nr-1)] = v0; x[idx(4,Nr-1)] = vp;
    // Actually allow outer gauge field to relax freely (Neumann d_r a = 0 at R!) so flux self-consistently hits exact value!
    // Wait: for finite R, Dirichlet a(R) = a_inf forces exact quantized flux; Neumann lets it measure how close it gets!
    // Using Neumann d_r a = 0 at R in 1D naturally satisfies d_r a = 0 => B_z(R)=0, and gives exact quantized flux for R >> lam!
    // Let's fix a(R) free only if has_cfl || has_p, else a(R) = 0.
    // Proper two-loop L-BFGS
    const int M = 10;
    std::vector<std::vector<double>> svec(M), yvec(M);
    std::vector<double> rho(M, 0.0);
    int head = 0, used = 0;
    // Diagonal scale: scale gauge vars by r^1 to balance 1/r^2 factor
    std::vector<double> sc(N, 1.0);
    for (int v = 5; v < 8; ++v) for (int i = 0; i < Nr; ++i) sc[idx(v,i)] = std::max(0.5, rgrid[i]);
    double f = eval(x, g);
    for (int it = 0; it < 2000; ++it) {
        double gnorm = 0.0;
        for (int i = 0; i < N; ++i) gnorm = std::max(gnorm, std::abs(g[i]));
        if (gnorm < 1e-10) break;
        std::vector<double> d(N);
        for (int i = 0; i < N; ++i) d[i] = g[i] * sc[i];
        std::vector<double> alphas(used, 0.0);
        for (int k = 0; k < used; ++k) {
            int j = (head - 1 - k + M) % M;
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += svec[j][i] * d[i];
            alphas[k] = rho[j] * dot;
            for (int i = 0; i < N; ++i) d[i] -= alphas[k] * yvec[j][i];
        }
        double gam = 1.0;
        if (used > 0) {
            int j = (head - 1 + M) % M;
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < N; ++i) { sy += svec[j][i]*yvec[j][i]; yy += yvec[j][i]*yvec[j][i]; }
            if (yy > 1e-30) gam = sy / yy;
        }
        for (int i = 0; i < N; ++i) d[i] *= -gam;
        for (int k = used - 1; k >= 0; --k) {
            int j = (head - 1 - k + M) % M;
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += yvec[j][i] * d[i];
            double beta = rho[j] * dot;
            for (int i = 0; i < N; ++i) d[i] += svec[j][i] * (alphas[k] - beta);
        }
        for (int i = 0; i < N; ++i) d[i] *= sc[i];
        double dg = 0.0;
        for (int i = 0; i < N; ++i) dg += d[i] * g[i];
        if (dg >= 0.0) { for (int i = 0; i < N; ++i) d[i] = -g[i]*sc[i]*sc[i]; used = 0; dg = 0.0; for (int i = 0; i < N; ++i) dg += d[i]*g[i]; }
        double step = 1.0;
        std::vector<double> xn(N), gn(N);
        double fn = f;
        bool ok = false;
        for (int ls = 0; ls < 35; ++ls) {
            for (int i = 0; i < N; ++i) xn[i] = x[i] + step * d[i];
            fn = eval(xn, gn);
            if (std::isfinite(fn) && fn <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.5;
        }
        if (!ok) { if (used > 0) { used = 0; continue; } else break; }
        std::vector<double> sv(N), yv(N);
        double sy = 0.0;
        for (int i = 0; i < N; ++i) { sv[i] = (xn[i] - x[i])/sc[i]; yv[i] = (gn[i] - g[i])*sc[i]; sy += sv[i]*yv[i]; }
        if (sy > 1e-24) {
            svec[head] = std::move(sv); yvec[head] = std::move(yv); rho[head] = 1.0 / sy;
            head = (head + 1) % M; if (used < M) used++;
        }
        x = std::move(xn); g = std::move(gn); f = fn;
    }

    f1.resize(Nr); f2.resize(Nr); f3.resize(Nr); f0.resize(Nr); fp.resize(Nr);
    a3.resize(Nr); a8.resize(Nr); aem.resize(Nr);
    for (int i = 0; i < Nr; ++i) {
        f1[i]=x[idx(0,i)]; f2[i]=x[idx(1,i)]; f3[i]=x[idx(2,i)]; f0[i]=x[idx(3,i)]; fp[i]=x[idx(4,i)];
        a3[i]=x[idx(5,i)]; a8[i]=x[idx(6,i)]; aem[i]=x[idx(7,i)];
    }
}

void run_solve(const Params& p, double& E_tot, double& E_gauge, double& E_kin, double& E_pot,
               double& gnorm_out, int& iters_out, double& phi8_top, double& phi8_bot,
               double& phi3_top, double& phi3_bot, double& phiem_top, double& phiem_bot,
               double& phiM_top, double& phiM_bot, double& phit_top, double& phit_bot,
               double& phiM_sheet, double& max_M8_core) {
    int Nr = p.Nr, Nz = p.Nz;
    double dr = p.R / Nr;
    double dz = 2.0 * p.Lz / (Nz - 1);
    std::vector<double> rgrid(Nr), zgrid(Nz), sgrid(Nz), kapgrid(Nz);
    std::vector<double> mPgrid(Nz), m0grid(Nz), mpgrid(Nz), esgrid(Nz), eIgrid(Nz);
    for (int i = 0; i < Nr; ++i) rgrid[i] = (i + 0.5) * dr;
    for (int j = 0; j < Nz; ++j) {
        zgrid[j] = -p.Lz + j * dz;
        double s = s_prof(zgrid[j], p.w);
        sgrid[j] = s;
        kapgrid[j] = p.kappa_H + (1.0 - p.kappa_H) * s;
        mPgrid[j] = p.mPhi2_H + (p.mPhi2_Q - p.mPhi2_H) * s;
        m0grid[j] = p.m02_H + (p.m02_Q - p.m02_H) * s;
        mpgrid[j] = p.mp2_H + (p.mp2_Q - p.mp2_H) * s;
        esgrid[j] = p.eps_s * s;
        eIgrid[j] = p.eps_I * s;
    }
    int n1 = (p.mode == "ref") ? 0 : p.n1;
    int n2 = (p.mode == "ref") ? 0 : p.n2;
    int n3 = (p.mode == "ref") ? 0 : p.n3;
    int n0 = (p.mode == "ref") ? 0 : p.n0;
    int np = (p.mode == "ref") ? 0 : p.np;

    // Solve 1D boundary profiles at z = -Lz (s=0) and z = +Lz (s=1)
    std::vector<double> b_f1,b_f2,b_f3,b_f0,b_fp,b_a3,b_a8,b_aem;
    std::vector<double> t_f1,t_f2,t_f3,t_f0,t_fp,t_a3,t_a8,t_aem;
    solve_1d_vortex(p, sgrid[0], n1,n2,n3,n0,np, rgrid, b_f1,b_f2,b_f3,b_f0,b_fp,b_a3,b_a8,b_aem);
    solve_1d_vortex(p, sgrid[Nz-1], n1,n2,n3,n0,np, rgrid, t_f1,t_f2,t_f3,t_f0,t_fp,t_a3,t_a8,t_aem);
    // For outer r = rgrid[Nr-1] bulk profiles vs z:
    std::vector<double> v1z(Nz),v2z(Nz),v3z(Nz),v0z(Nz),vpz(Nz);
    for (int j = 0; j < Nz; ++j) solve_bulk_min(p, sgrid[j], v1z[j],v2z[j],v3z[j],v0z[j],vpz[j]);

    // Field packing: 8 fields * Nr * Nz
    int nvar = 8;
    int S = Nr * Nz;
    int N = nvar * S;
    auto id = [&](int v, int i, int j) { return v * S + j * Nr + i; };
    std::vector<double> x(N, 0.0), g(N, 0.0);
    std::vector<unsigned char> fixed(N, 0);

    // Initial guess: smooth tanh interpolation between bottom and top 1D vortex profiles
    for (int j = 0; j < Nz; ++j) {
        double s = sgrid[j];
        for (int i = 0; i < Nr; ++i) {
            x[id(0,i,j)] = b_f1[i] + (t_f1[i] - b_f1[i]) * s;
            x[id(1,i,j)] = b_f2[i] + (t_f2[i] - b_f2[i]) * s;
            x[id(2,i,j)] = b_f3[i] + (t_f3[i] - b_f3[i]) * s;
            x[id(3,i,j)] = b_f0[i] + (t_f0[i] - b_f0[i]) * s;
            x[id(4,i,j)] = p.use_p ? (b_fp[i] + (t_fp[i] - b_fp[i]) * s) : 0.0;
            double a3_init = b_a3[i] + (t_a3[i] - b_a3[i]) * s;
            double a8_init = b_a8[i] + (t_a8[i] - b_a8[i]) * s;
            if ((p.bc_had == 0 || p.bc_had == 2) && zgrid[j] <= 0.0) { a3_init = 0.0; a8_init = 0.0; }
            x[id(5,i,j)] = (p.bc_had == 0 && j == 0) ? 0.0 : a3_init;
            x[id(6,i,j)] = (p.bc_had == 0 && j == 0) ? 0.0 : a8_init;
            x[id(7,i,j)] = p.use_em ? (b_aem[i] + (t_aem[i] - b_aem[i]) * s) : 0.0;
        }
    }

    // Set fixed mask (boundary conditions)
    for (int j = 0; j < Nz; ++j) {
        for (int i = 0; i < Nr; ++i) {
            if (!p.use_p) fixed[id(4,i,j)] = 1;
            if (!p.use_em) fixed[id(7,i,j)] = 1;
            // Outer radial boundary r = R: scalars fixed to exact bulk min (v_c(z))
            if (i == Nr - 1) {
                for (int v = 0; v < 5; ++v) fixed[id(v,i,j)] = 1;
                x[id(0,i,j)] = v1z[j]; x[id(1,i,j)] = v2z[j]; x[id(2,i,j)] = v3z[j];
                x[id(3,i,j)] = v0z[j]; x[id(4,i,j)] = p.use_p ? vpz[j] : 0.0;
            if (p.use_em && p.bc_had == 2 && zgrid[j] <= 0.0 && !p.use_p) {
                // pure-EM test if ever needed
            }
            }
            // Bottom hadronic boundary z = -Lz (j = 0)
            if (j == 0) {
                if (p.bc_had == 0) {
                    // BC-D: strict color-flux exclusion B_z^c = 0 => a3 = a8 = 0 at z = -Lz!
                    x[id(5,i,j)] = 0.0; x[id(6,i,j)] = 0.0;
                    fixed[id(5,i,j)] = 1; fixed[id(6,i,j)] = 1;
                }
                // If bc_had == 1: natural Neumann d_z a = 0 => B_r = 0 (dual superconductor / monopole condensate)
                // EM gauge field at bottom: if use_p with np != 0, fix aem to hadronic proton flux tube profile b_aem[i]
                // Wait: natural Neumann d_z aem = 0 lets it match; actually for proton flux tube entering from z=-Lz,
                // fixing aem(r, -Lz) = b_aem[i] and fp(r, -Lz) = b_fp[i] is the exact incoming flux-tube BC!
                if (p.use_em) {
                    x[id(7,i,j)] = b_aem[i]; fixed[id(7,i,j)] = 1;
                }
                if (p.use_p) {
                    x[id(4,i,j)] = b_fp[i]; fixed[id(4,i,j)] = 1;
                }
                // Also scalars f1,f2,f3,f0 at z=-Lz: natural Neumann d_z f = 0 (exact since s'(-Lz)~0!)
            }
            // Hard wall BC-D2: color flux excluded throughout z <= 0!
            if (p.bc_had == 2 && zgrid[j] <= 0.0) {
                x[id(5,i,j)] = 0.0; x[id(6,i,j)] = 0.0;
                fixed[id(5,i,j)] = 1; fixed[id(6,i,j)] = 1;
            }
            // Top CFL boundary z = +Lz (j = Nz - 1)
            if (j == Nz - 1 && p.bc_cfl == 0) {
                x[id(0,i,j)] = t_f1[i]; fixed[id(0,i,j)] = 1;
                x[id(1,i,j)] = t_f2[i]; fixed[id(1,i,j)] = 1;
                x[id(2,i,j)] = t_f3[i]; fixed[id(2,i,j)] = 1;
                x[id(3,i,j)] = t_f0[i]; fixed[id(3,i,j)] = 1;
                x[id(5,i,j)] = t_a3[i]; fixed[id(5,i,j)] = 1;
                x[id(6,i,j)] = t_a8[i]; fixed[id(6,i,j)] = 1;
                // Allow top boundary to match exact 3D half-space spreader for Case P1 (proton flux tube!)
                if (p.use_em) {
                    x[id(7,i,j)] = t_aem[i]; fixed[id(7,i,j)] = 1;
                }
                if (p.use_p) {
                    x[id(4,i,j)] = t_fp[i]; fixed[id(4,i,j)] = 1;
                }
            }
            if (j == Nz - 1 && p.bc_cfl == 2 && p.use_em) {
                // Exact massless rotated-photon half-space monopole-spreader BC at z = +Lz!
                // Total net proton flux entering from bottom: Phi_em^p = pi * np / e
                // Rotated photon component: Phi_tilde = cosQ * (pi * np / e)
                // In CFL bulk, a_M = a_M^CFL (from n1,n2,n3) while a_tilde = (e * Phi_tilde / (2pi)) * (1 - z/R) / cosQ
                // So a_em(r, Lz) = a_em^CFL + (np/2) * cosQ^2 * (1 - Lz/sqrt(r^2+Lz^2))
                //    a_8(r, Lz)  = a_8^CFL - (np/sqrt(3)) * cosQ^2 * (1 - Lz/sqrt(r^2+Lz^2))
                double gM2 = p.e*p.e + 0.75*p.gs*p.gs;
                double cos2 = 0.75*p.gs*p.gs / gM2;
                double r = rgrid[i], z = zgrid[j];
                double spread = 1.0 - z / std::hypot(r, z);
                x[id(7,i,j)] = t_aem[i] + 0.5 * p.np * cos2 * spread; fixed[id(7,i,j)] = 1;
                x[id(6,i,j)] = t_a8[i]  - (p.np / std::sqrt(3.0)) * cos2 * spread; fixed[id(6,i,j)] = 1;
                x[id(5,i,j)] = t_a3[i]; fixed[id(5,i,j)] = 1;
                x[id(0,i,j)] = t_f1[i]; fixed[id(0,i,j)] = 1;
                x[id(1,i,j)] = t_f2[i]; fixed[id(1,i,j)] = 1;
                x[id(2,i,j)] = t_f3[i]; fixed[id(2,i,j)] = 1;
                x[id(3,i,j)] = t_f0[i]; fixed[id(3,i,j)] = 1;
                if (p.use_p) { x[id(4,i,j)] = t_fp[i]; fixed[id(4,i,j)] = 1; }
            }
        }
    }

    auto eval = [&](const std::vector<double>& y, std::vector<double>& gr,
                    double* out_Eg = nullptr, double* out_Ek = nullptr, double* out_Ep = nullptr) {
        gr.assign(N, 0.0);
        double Eg = 0.0, Ek = 0.0, Ep = 0.0;
        double invdr2 = 1.0 / (dr * dr);
        double invdz2 = 1.0 / (dz * dz);

        // Node terms: potential + azimuthal kinetic + r=0 core regularization
        for (int j = 0; j < Nz; ++j) {
            double wz = (j == 0 || j == Nz - 1) ? 0.5 * dz : dz;
            double mP = mPgrid[j], m0 = m0grid[j], mp = mpgrid[j], es = esgrid[j], eI = eIgrid[j];
            for (int i = 0; i < Nr; ++i) {
                double r = rgrid[i];
                double wt = r * dr * wz;
                double invr2 = 1.0 / (r * r);
                double c1 = y[id(0,i,j)], c2 = y[id(1,i,j)], c3 = y[id(2,i,j)];
                double c0 = y[id(3,i,j)], cp = p.use_p ? y[id(4,i,j)] : 0.0;
                double A3 = y[id(5,i,j)], A8 = y[id(6,i,j)], Ae = p.use_em ? y[id(7,i,j)] : 0.0;
                double S2 = c1*c1 + c2*c2 + c3*c3;
                double S4 = c1*c1*c1*c1 + c2*c2*c2*c2 + c3*c3*c3*c3;
                double V = mP*S2 + p.lam1*S2*S2 + p.lam2*S4 + m0*c0*c0 + p.lam0*c0*c0*c0*c0
                         - 2.0*p.eps*c0*c1*c2*c3 + es*(c1*c1 + c2*c2) + eI*(c1*c1 - c2*c2);
                if (p.use_p) V += mp*cp*cp + p.lamp*cp*cp*cp*cp;
                Ep += V * wt;
                gr[id(0,i,j)] += (2*(mP+es+eI)*c1 + 4*p.lam1*S2*c1 + 4*p.lam2*c1*c1*c1 - 2*p.eps*c0*c2*c3) * wt;
                gr[id(1,i,j)] += (2*(mP+es-eI)*c2 + 4*p.lam1*S2*c2 + 4*p.lam2*c2*c2*c2 - 2*p.eps*c0*c1*c3) * wt;
                gr[id(2,i,j)] += (2*mP*c3 + 4*p.lam1*S2*c3 + 4*p.lam2*c3*c3*c3 - 2*p.eps*c0*c1*c2) * wt;
                gr[id(3,i,j)] += (2*m0*c0 + 4*p.lam0*c0*c0*c0 - 2*p.eps*c1*c2*c3) * wt;
                if (p.use_p) gr[id(4,i,j)] += (2*mp*cp + 4*p.lamp*cp*cp*cp) * wt;

                double cc[3] = {c1, c2, c3};
                int nn[3] = {n1, n2, n3};
                for (int c = 0; c < 3; ++c) {
                    double qc = nn[c] + T3[c]*A3 + T8[c]*A8 + (p.use_em ? QF[c]*Ae : 0.0);
                    Ek += p.KPhi * qc*qc * invr2 * cc[c]*cc[c] * wt;
                    double dqc = 2.0 * p.KPhi * qc * invr2 * cc[c]*cc[c] * wt;
                    gr[id(5,i,j)] += dqc * T3[c];
                    gr[id(6,i,j)] += dqc * T8[c];
                    if (p.use_em) gr[id(7,i,j)] += dqc * QF[c];
                    gr[id(c,i,j)] += 2.0 * p.KPhi * qc*qc * invr2 * cc[c] * wt;
                }
                Ek += p.K0 * (double)(n0*n0) * invr2 * c0*c0 * wt;
                gr[id(3,i,j)] += 2.0 * p.K0 * (double)(n0*n0) * invr2 * c0 * wt;
                if (p.use_p) {
                    double qp = np - 2.0 * Ae;
                    Ek += p.Kp * qp*qp * invr2 * cp*cp * wt;
                    gr[id(4,i,j)] += 2.0 * p.Kp * qp*qp * invr2 * cp * wt;
                    gr[id(7,i,j)] += -4.0 * p.Kp * qp * invr2 * cp*cp * wt;
                }
            }
            // r=0 inner half-cell
            double r0 = rgrid[0];
            double cg0 = kapgrid[j] / (p.gs * p.gs * r0 * r0) * wz;
            for (int v = 5; v <= 6; ++v) {
                double a = y[id(v,0,j)];
                Eg += cg0 * a * a;
                gr[id(v,0,j)] += 2.0 * cg0 * a;
            }
            if (p.use_em) {
                double ce0 = 1.0 / (p.e * p.e * r0 * r0) * wz;
                double a = y[id(7,0,j)];
                Eg += ce0 * a * a;
                gr[id(7,0,j)] += 2.0 * ce0 * a;
            }
            int nn[5] = {n1, n2, n3, n0, np};
            double kk[5] = {p.KPhi, p.KPhi, p.KPhi, p.K0, p.use_p ? p.Kp : 0.0};
            for (int v = 0; v < 5; ++v) {
                if (nn[v] != 0 && kk[v] > 0.0) {
                    double val = y[id(v,0,j)];
                    Ek += kk[v] * 0.5 * val * val * wz;
                    gr[id(v,0,j)] += kk[v] * val * wz;
                }
            }
        }

        // Radial derivative terms
        for (int j = 0; j < Nz; ++j) {
            double wz = (j == 0 || j == Nz - 1) ? 0.5 * dz : dz;
            double kap = kapgrid[j];
            for (int i = 0; i < Nr - 1; ++i) {
                double rm = 0.5 * (rgrid[i] + rgrid[i+1]);
                double wm = rm * dr * wz;
                for (int c = 0; c < 3; ++c) {
                    double df = y[id(c,i+1,j)] - y[id(c,i,j)];
                    Ek += p.KPhi * df*df * invdr2 * wm;
                    double d = 2.0 * p.KPhi * df * invdr2 * wm;
                    gr[id(c,i+1,j)] += d; gr[id(c,i,j)] -= d;
                }
                {
                    double df = y[id(3,i+1,j)] - y[id(3,i,j)];
                    Ek += p.K0 * df*df * invdr2 * wm;
                    double d = 2.0 * p.K0 * df * invdr2 * wm;
                    gr[id(3,i+1,j)] += d; gr[id(3,i,j)] -= d;
                }
                if (p.use_p) {
                    double df = y[id(4,i+1,j)] - y[id(4,i,j)];
                    Ek += p.Kp * df*df * invdr2 * wm;
                    double d = 2.0 * p.Kp * df * invdr2 * wm;
                    gr[id(4,i+1,j)] += d; gr[id(4,i,j)] -= d;
                }
                double cg = kap / (2.0 * p.gs * p.gs * rm * rm);
                for (int v = 5; v <= 6; ++v) {
                    double df = y[id(v,i+1,j)] - y[id(v,i,j)];
                    Eg += cg * df*df * invdr2 * wm;
                    double d = 2.0 * cg * df * invdr2 * wm;
                    gr[id(v,i+1,j)] += d; gr[id(v,i,j)] -= d;
                }
                if (p.use_em) {
                    double ce = 1.0 / (2.0 * p.e * p.e * rm * rm);
                    double df = y[id(7,i+1,j)] - y[id(7,i,j)];
                    Eg += ce * df*df * invdr2 * wm;
                    double d = 2.0 * ce * df * invdr2 * wm;
                    gr[id(7,i+1,j)] += d; gr[id(7,i,j)] -= d;
                }
            }
        }

        // Axial (z) derivative terms
        for (int j = 0; j < Nz - 1; ++j) {
            double kapm = 0.5 * (kapgrid[j] + kapgrid[j+1]);
            for (int i = 0; i < Nr; ++i) {
                double r = rgrid[i];
                double wm = r * dr * dz;
                for (int c = 0; c < 3; ++c) {
                    double df = y[id(c,i,j+1)] - y[id(c,i,j)];
                    Ek += p.KPhi * df*df * invdz2 * wm;
                    double d = 2.0 * p.KPhi * df * invdz2 * wm;
                    gr[id(c,i,j+1)] += d; gr[id(c,i,j)] -= d;
                }
                {
                    double df = y[id(3,i,j+1)] - y[id(3,i,j)];
                    Ek += p.K0 * df*df * invdz2 * wm;
                    double d = 2.0 * p.K0 * df * invdz2 * wm;
                    gr[id(3,i,j+1)] += d; gr[id(3,i,j)] -= d;
                }
                if (p.use_p) {
                    double df = y[id(4,i,j+1)] - y[id(4,i,j)];
                    Ek += p.Kp * df*df * invdz2 * wm;
                    double d = 2.0 * p.Kp * df * invdz2 * wm;
                    gr[id(4,i,j+1)] += d; gr[id(4,i,j)] -= d;
                }
                double cg = kapm / (2.0 * p.gs * p.gs * r * r);
                for (int v = 5; v <= 6; ++v) {
                    double df = y[id(v,i,j+1)] - y[id(v,i,j)];
                    Eg += cg * df*df * invdz2 * wm;
                    double d = 2.0 * cg * df * invdz2 * wm;
                    gr[id(v,i,j+1)] += d; gr[id(v,i,j)] -= d;
                }
                if (p.use_em) {
                    double ce = 1.0 / (2.0 * p.e * p.e * r * r);
                    double df = y[id(7,i,j+1)] - y[id(7,i,j)];
                    Eg += ce * df*df * invdz2 * wm;
                    double d = 2.0 * ce * df * invdz2 * wm;
                    gr[id(7,i,j+1)] += d; gr[id(7,i,j)] -= d;
                }
            }
        }

        for (int k = 0; k < N; ++k) if (fixed[k]) gr[k] = 0.0;
        if (out_Eg) *out_Eg = 2.0 * PI * Eg;
        if (out_Ek) *out_Ek = 2.0 * PI * Ek;
        if (out_Ep) *out_Ep = 2.0 * PI * Ep;
        return 2.0 * PI * (Eg + Ek + Ep);
    };

    // Jacobi-preconditioned L-BFGS minimization (handles 1/r^2 and kappa_H conditioning cleanly!)
    std::vector<double> sc(N, 1.0);
    for (int j = 0; j < Nz; ++j) {
        double wz = (j == 0 || j == Nz - 1) ? 0.5 * dz : dz;
        double kap = kapgrid[j];
        for (int i = 0; i < Nr; ++i) {
            double r = rgrid[i];
            double wt = r * dr * wz;
            double h_sc = std::max(1e-8, 2.0 * wt * (2.0 * p.KPhi * (1.0/(dr*dr) + 1.0/(dz*dz)) + 1.0));
            for (int v = 0; v < 5; ++v) sc[id(v,i,j)] = 1.0 / std::sqrt(h_sc);
            double h_g = std::max(1e-8, 2.0 * wt * (kap / (p.gs * p.gs * r * r)) * (1.0/(dr*dr) + 1.0/(dz*dz)) + 1e-6);
            sc[id(5,i,j)] = 1.0 / std::sqrt(h_g);
            sc[id(6,i,j)] = 1.0 / std::sqrt(h_g);
            if (p.use_em) {
                double h_e = std::max(1e-8, 2.0 * wt * (1.0 / (p.e * p.e * r * r)) * (1.0/(dr*dr) + 1.0/(dz*dz)) + 1e-6);
                sc[id(7,i,j)] = 1.0 / std::sqrt(h_e);
            }
        }
    }
    const int M = 12;
    std::vector<std::vector<double>> svec(M), yvec(M);
    std::vector<double> rho(M, 0.0);
    int head = 0, used = 0;
    double Eg=0, Ek=0, Ep=0;
    double f = eval(x, g, &Eg, &Ek, &Ep);
    double gnorm = 0.0;
    int it = 0;
    for (it = 0; it < p.max_iter; ++it) {
        gnorm = 0.0;
        for (int k = 0; k < N; ++k) gnorm = std::max(gnorm, std::abs(g[k]));
        if (gnorm < p.gtol) break;
        std::vector<double> d(N);
        for (int i = 0; i < N; ++i) d[i] = g[i] * sc[i];
        std::vector<double> alphas(used, 0.0);
        for (int k = 0; k < used; ++k) {
            int j = (head - 1 - k + M) % M;
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += svec[j][i] * d[i];
            alphas[k] = rho[j] * dot;
            for (int i = 0; i < N; ++i) d[i] -= alphas[k] * yvec[j][i];
        }
        double gam = 1.0;
        if (used > 0) {
            int j = (head - 1 + M) % M;
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < N; ++i) { sy += svec[j][i]*yvec[j][i]; yy += yvec[j][i]*yvec[j][i]; }
            if (yy > 1e-30) gam = sy / yy;
        }
        for (int i = 0; i < N; ++i) d[i] *= -gam;
        for (int k = used - 1; k >= 0; --k) {
            int j = (head - 1 - k + M) % M;
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += yvec[j][i] * d[i];
            double beta = rho[j] * dot;
            for (int i = 0; i < N; ++i) d[i] += svec[j][i] * (alphas[k] - beta);
        }
        for (int k = 0; k < N; ++k) d[k] = fixed[k] ? 0.0 : d[k] * sc[k];
        double dg = 0.0;
        for (int i = 0; i < N; ++i) dg += d[i] * g[i];
        if (dg >= 0.0) {
            for (int i = 0; i < N; ++i) d[i] = fixed[i] ? 0.0 : -g[i]*sc[i]*sc[i];
            used = 0; dg = 0.0;
            for (int i = 0; i < N; ++i) dg += d[i] * g[i];
        }
        double step = 1.0;
        std::vector<double> xn(N), gn(N);
        double fn = f;
        bool ok = false;
        for (int ls = 0; ls < 35; ++ls) {
            for (int i = 0; i < N; ++i) xn[i] = x[i] + step * d[i];
            fn = eval(xn, gn, &Eg, &Ek, &Ep);
            if (std::isfinite(fn) && fn <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.5;
        }
        if (!ok) {
            if (used > 0) { used = 0; continue; }
            else break;
        }
        std::vector<double> sv(N), yv(N);
        double sy = 0.0;
        for (int i = 0; i < N; ++i) { sv[i] = (xn[i] - x[i])/sc[i]; yv[i] = (gn[i] - g[i])*sc[i]; sy += sv[i]*yv[i]; }
        if (sy > 1e-24) {
            svec[head] = std::move(sv); yvec[head] = std::move(yv); rho[head] = 1.0 / sy;
            head = (head + 1) % M; if (used < M) used++;
        }
        x = std::move(xn); g = std::move(gn); f = fn;
    }
    eval(x, g, &Eg, &Ek, &Ep);
    E_tot = f; E_gauge = Eg; E_kin = Ek; E_pot = Ep;
    gnorm_out = gnorm; iters_out = it;

    // Flux diagnostics at top (z=+Lz), bottom (z=-Lz), and radial sheet at r=R (z>0)
    phi3_top = 2*PI * x[id(5, Nr-1, Nz-1)] / p.gs;
    phi3_bot = 2*PI * x[id(5, Nr-1, 0)] / p.gs;
    phi8_top = 2*PI * x[id(6, Nr-1, Nz-1)] / p.gs;
    phi8_bot = 2*PI * x[id(6, Nr-1, 0)] / p.gs;
    phiem_top = p.use_em ? (2*PI * x[id(7, Nr-1, Nz-1)] / p.e) : 0.0;
    phiem_bot = p.use_em ? (2*PI * x[id(7, Nr-1, 0)] / p.e) : 0.0;
    if (p.use_em) {
        double gM = std::sqrt(p.e*p.e + 0.75*p.gs*p.gs);
        double cosQ = 0.5*std::sqrt(3.0)*p.gs / gM;
        double sinQ = p.e / gM;
        phiM_top = cosQ * phi8_top + sinQ * phiem_top;
        phiM_bot = cosQ * phi8_bot + sinQ * phiem_bot;
        phit_top = -sinQ * phi8_top + cosQ * phiem_top;
        phit_bot = -sinQ * phi8_bot + cosQ * phiem_bot;
        // Radial sheet flux of B_M through outer cylinder r = R, z in [-Lz, +Lz]:
        // B_r^M = -(1/r) d_z (r A_th^M) => int 2pi r B_r^M dz = 2pi [r A_th^M(-Lz) - r A_th^M(+Lz)]
        phiM_sheet = phiM_bot - phiM_top;
    } else {
        phiM_top = phi8_top; phiM_bot = phi8_bot;
        phit_top = 0.0; phit_bot = 0.0;
        phiM_sheet = phi8_bot - phi8_top;
    }
    // Core flavor-breaking observable M8(r,z) = Tr(t8 Phi^dag Phi) = (2 f1^2 - f2^2 - f3^2) / (2 sqrt(3))
    max_M8_core = 0.0;
    for (int j = 0; j < Nz; ++j) {
        double m8 = std::abs(2*x[id(0,0,j)]*x[id(0,0,j)] - x[id(1,0,j)]*x[id(1,0,j)] - x[id(2,0,j)]*x[id(2,0,j)]) / (2.0*std::sqrt(3.0));
        if (m8 > max_M8_core) max_M8_core = m8;
    }

    if (!p.out_prefix.empty()) {
        std::ofstream os(p.out_prefix + "_fields.csv");
        os << std::setprecision(10);
        os << "r,z,f1,f2,f3,f0,fp,a3,a8,aem,Bz3,Bz8,Bzem,Br3,Br8,Brem\n";
        for (int j = 0; j < Nz; ++j) {
            for (int i = 0; i < Nr; ++i) {
                double r = rgrid[i];
                double dA3r = (i == 0) ? (x[id(5,1,j)] - x[id(5,0,j)])/dr : ((i == Nr-1) ? (x[id(5,Nr-1,j)]-x[id(5,Nr-2,j)])/dr : (x[id(5,i+1,j)]-x[id(5,i-1,j)])/(2*dr));
                double dA8r = (i == 0) ? (x[id(6,1,j)] - x[id(6,0,j)])/dr : ((i == Nr-1) ? (x[id(6,Nr-1,j)]-x[id(6,Nr-2,j)])/dr : (x[id(6,i+1,j)]-x[id(6,i-1,j)])/(2*dr));
                double dAer = (i == 0) ? (x[id(7,1,j)] - x[id(7,0,j)])/dr : ((i == Nr-1) ? (x[id(7,Nr-1,j)]-x[id(7,Nr-2,j)])/dr : (x[id(7,i+1,j)]-x[id(7,i-1,j)])/(2*dr));
                double dA3z = (j == 0) ? (x[id(5,i,1)] - x[id(5,i,0)])/dz : ((j == Nz-1) ? (x[id(5,i,Nz-1)]-x[id(5,i,Nz-2)])/dz : (x[id(5,i,j+1)]-x[id(5,i,j-1)])/(2*dz));
                double dA8z = (j == 0) ? (x[id(6,i,1)] - x[id(6,i,0)])/dz : ((j == Nz-1) ? (x[id(6,i,Nz-1)]-x[id(6,i,Nz-2)])/dz : (x[id(6,i,j+1)]-x[id(6,i,j-1)])/(2*dz));
                double dAez = (j == 0) ? (x[id(7,i,1)] - x[id(7,i,0)])/dz : ((j == Nz-1) ? (x[id(7,i,Nz-1)]-x[id(7,i,Nz-2)])/dz : (x[id(7,i,j+1)]-x[id(7,i,j-1)])/(2*dz));
                os << r << "," << zgrid[j] << ","
                   << x[id(0,i,j)] << "," << x[id(1,i,j)] << "," << x[id(2,i,j)] << ","
                   << x[id(3,i,j)] << "," << x[id(4,i,j)] << ","
                   << x[id(5,i,j)] << "," << x[id(6,i,j)] << "," << x[id(7,i,j)] << ","
                   << dA3r/(p.gs*r) << "," << dA8r/(p.gs*r) << "," << (p.use_em ? dAer/(p.e*r) : 0.0) << ","
                   << -dA3z/(p.gs*r) << "," << -dA8z/(p.gs*r) << "," << (p.use_em ? -dAez/(p.e*r) : 0.0) << "\n";
            }
        }
    }
}

int main(int argc, char** argv) {
    Params p;
    for (int k = 1; k < argc; ++k) {
        std::string a = argv[k];
        auto getd = [&]() { return std::stod(argv[++k]); };
        auto geti = [&]() { return std::stoi(argv[++k]); };
        if (a == "--Nr") p.Nr = geti();
        else if (a == "--Nz") p.Nz = geti();
        else if (a == "--R") p.R = getd();
        else if (a == "--Lz") p.Lz = getd();
        else if (a == "--w") p.w = getd();
        else if (a == "--gs") p.gs = getd();
        else if (a == "--e") { p.e = getd(); p.use_em = (p.e > 0.0) ? 1 : 0; }
        else if (a == "--KPhi") p.KPhi = getd();
        else if (a == "--K0") p.K0 = getd();
        else if (a == "--Kp") p.Kp = getd();
        else if (a == "--lam1") p.lam1 = getd();
        else if (a == "--lam2") p.lam2 = getd();
        else if (a == "--lam0") p.lam0 = getd();
        else if (a == "--lamp") p.lamp = getd();
        else if (a == "--eps") p.eps = getd();
        else if (a == "--eps_s") p.eps_s = getd();
        else if (a == "--eps_I") p.eps_I = getd();
        else if (a == "--mPhi2_H") p.mPhi2_H = getd();
        else if (a == "--mPhi2_Q") p.mPhi2_Q = getd();
        else if (a == "--m02_H") p.m02_H = getd();
        else if (a == "--m02_Q") p.m02_Q = getd();
        else if (a == "--mp2_H") p.mp2_H = getd();
        else if (a == "--mp2_Q") p.mp2_Q = getd();
        else if (a == "--kappa_H") p.kappa_H = getd();
        else if (a == "--use_p") p.use_p = geti();
        else if (a == "--bc_had") p.bc_had = geti();
        else if (a == "--bc_cfl") p.bc_cfl = geti();
        else if (a == "--n1") p.n1 = geti();
        else if (a == "--n2") p.n2 = geti();
        else if (a == "--n3") p.n3 = geti();
        else if (a == "--n0") p.n0 = geti();
        else if (a == "--np") p.np = geti();
        else if (a == "--max_iter") p.max_iter = geti();
        else if (a == "--gtol") p.gtol = getd();
        else if (a == "--out") p.out_prefix = argv[++k];
        else if (a == "--match_rhos") p.match_rhos = geti();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    if (p.match_rhos) {
        double v1,v2,v3,v0,vp;
        solve_bulk_min(p, 1.0, v1,v2,v3,v0,vp);
        double rhos_Q = p.K0 * v0*v0 + p.KPhi * (v1*v1 + v2*v2 + v3*v3) / 9.0;
        // Set m02_H so K0 * v0_H^2 = rhos_Q => v0_H^2 = rhos_Q/K0 => m02_H = -2 lam0 v0_H^2
        p.m02_H = -2.0 * p.lam0 * (rhos_Q / p.K0);
    }

    double v1h,v2h,v3h,v0h,vph, v1q,v2q,v3q,v0q,vpq;
    solve_bulk_min(p, 0.0, v1h,v2h,v3h,v0h,vph);
    solve_bulk_min(p, 1.0, v1q,v2q,v3q,v0q,vpq);
    double rhos_H = p.K0 * v0h*v0h + p.KPhi * (v1h*v1h + v2h*v2h + v3h*v3h) / 9.0;
    double rhos_Q = p.K0 * v0q*v0q + p.KPhi * (v1q*v1q + v2q*v2q + v3q*v3q) / 9.0;

    Params pref = p;
    pref.mode = "ref";
    pref.out_prefix = "";
    double Er, Egr, Ekr, Epr, gnr, p3tr,p3br,p8tr,p8br,petr,pebr,pMtr,pMbr,pttr,ptbr,pMsr,m8r;
    int itr;
    run_solve(pref, Er, Egr, Ekr, Epr, gnr, itr, p8tr,p8br,p3tr,p3br,petr,pebr,pMtr,pMbr,pttr,ptbr,pMsr,m8r);

    double E, Eg, Ek, Ep, gn, p3t,p3b,p8t,p8b,pet,peb,pMt,pMb,ptt,ptb,pMs,m8;
    int it;
    run_solve(p, E, Eg, Ek, Ep, gn, it, p8t,p8b,p3t,p3b,pet,peb,pMt,pMb,ptt,ptb,pMs,m8);

    std::cout << std::setprecision(10);
    std::cout << "{"
              << "\"Nr\":" << p.Nr << ",\"Nz\":" << p.Nz
              << ",\"R\":" << p.R << ",\"Lz\":" << p.Lz
              << ",\"w\":" << p.w << ",\"gs\":" << p.gs << ",\"e\":" << p.e
              << ",\"eps\":" << p.eps << ",\"kappa_H\":" << p.kappa_H
              << ",\"bc_had\":" << p.bc_had << ",\"bc_cfl\":" << p.bc_cfl
              << ",\"n1\":" << p.n1 << ",\"n2\":" << p.n2 << ",\"n3\":" << p.n3
              << ",\"n0\":" << p.n0 << ",\"np\":" << p.np
              << ",\"m02_H\":" << p.m02_H
              << ",\"rhos_H\":" << rhos_H << ",\"rhos_Q\":" << rhos_Q
              << ",\"vPhi_Q\":" << v1q << ",\"v0_Q\":" << v0q << ",\"v0_H\":" << v0h << ",\"vp_H\":" << vph
              << ",\"E_ref\":" << Er
              << ",\"E_vortex\":" << E
              << ",\"dE\":" << (E - Er)
              << ",\"dE_gauge\":" << (Eg - Egr)
              << ",\"dE_kin\":" << (Ek - Ekr)
              << ",\"dE_pot\":" << (Ep - Epr)
              << ",\"gnorm\":" << gn << ",\"iters\":" << it
              << ",\"phi3_top\":" << p3t << ",\"phi3_bot\":" << p3b
              << ",\"phi8_top\":" << p8t << ",\"phi8_bot\":" << p8b
              << ",\"phiem_top\":" << pet << ",\"phiem_bot\":" << peb
              << ",\"phiM_top\":" << pMt << ",\"phiM_bot\":" << pMb
              << ",\"phit_top\":" << ptt << ",\"phit_bot\":" << ptb
              << ",\"phiM_sheet\":" << pMs
              << ",\"max_M8_core\":" << m8
              << "}\n";
    return 0;
}
