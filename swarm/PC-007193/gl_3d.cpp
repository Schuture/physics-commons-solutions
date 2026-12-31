// Solver 2: Full 3D Lattice Gauge-Higgs GL Solver for Hadronic-CFL Vortex Junctions
// Exact gauge-invariant discretization of SU(3)_C Cartan U(1)_3 x U(1)_8 + U(1)_B (phi_0) + 3x3 diag(Phi_1,Phi_2,Phi_3).
// Compares in the EXACT SAME 3D box with identical top/bottom/side BCs:
//   - ic=straight: 3x(1->1) vortices at equilateral triangle vertices x_c = R_v (cos th_c, sin th_c)
//   - ic=boojum:   3->3 colorful boojum (3 CFL vortices pinch to (0,0) at z=0, then split to 3 hadronic vortices)
//   - ic=abelian:  3->1_Ab Abelian CFL vortex (all 3 components wind at (0,0) for z in [0, z_split])
//   - ic=ref:      vortex-free domain-wall reference
//
// Free energy (lattice spacing a):
//   E = a^3 sum_x [ sum_{mu<nu} (kappa_C(z_p) / (g_s^2 a^4)) sum_{c=1}^3 P(F_{mu nu, c})
//                 + K_Phi sum_{c=1}^3 sum_mu |U_{mu,c}(x) Phi_c(x+mu) - Phi_c(x)|^2 / a^2
//                 + K_0 sum_mu |phi_0(x+mu) - phi_0(x)|^2 / a^2
//                 + V(Phi_1, Phi_2, Phi_3, phi_0; z) ]
// where U_{mu,c} = exp(i alpha_{mu,c}), alpha_1 + alpha_2 + alpha_3 = 0 (parameterized by beta_{mu,3}, beta_{mu,8}!):
//   alpha_{mu,c} = t3_c * beta_{mu,3} + t8_c * beta_{mu,8}
//   F_{mu nu, c} = alpha_{mu,c}(x) + alpha_{nu,c}(x+mu) - alpha_{mu,c}(x+nu) - alpha_{nu,c}(x)
//   P(F) = 0.5 * F^2 (non-compact, exact div B = 0 on every cube!) or 1 - cos(F) (compact, allows SU(3)_C GNO monopoles!).
//   Check continuum limit: sum_c (t^a_c)^2 = 1/2 => (1/(g_s^2 a^4)) * 0.5 * sum_c F_c^2 = (1/4) sum_{a=3,8} (F^a_{mu nu})^2!
//
// Note: uses exact diagonal gauge-invariant lattice energy + exact analytic gradient + L-BFGS!
// Compile: g++ -O3 -std=c++17 -o gl_3d gl_3d.cpp

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <complex>

struct Params {
    int Nx = 41, Ny = 41, Nz = 33; // odd so (0,0,0) is a grid site
    double a = 0.6;
    double w = 1.0;
    double gs = 1.5;
    double KPhi = 1.0, K0 = 1.0;
    double lam1 = 0.5, lam2 = 0.5, lam0 = 0.5;
    double eps = 0.5;
    double eps_s = 0.0, eps_I = 0.0;
    double mPhi2_H = 1.0, mPhi2_Q = -1.0;
    double m02_H = -1.0, m02_Q = 0.5;
    double kappa_H = 1.0;
    int match_rhos = 1;
    int compact = 0;     // 0 = non-compact 0.5*F^2, 1 = compact 1-cos(F)
    int bc_had = 0;      // 0 = Dirichlet gauge links=0 at z=-Lz, 1 = Neumann (free links at z=-Lz), 2 = Dirichlet links=0 for z<=0
    int bc_top_mode = 0; // 0 = 3 separated at R_v on top z=+Lz (same for all ICs), 1 = Abelian at (0,0) on top (for measuring tension)
    double Rv = 3.0;     // triangle radius (vortex separation d_v = sqrt(3)*Rv)
    double z_pinch = 0.0;// waist location for boojum/abelian IC
    double L_bend = 6.0; // bending height for boojum IC
    int pin_waist = 0;   // 1 = pin Phi_c at triangle radius pin_r on z=0
    double pin_r = 0.0;  // target waist radius when pin_waist=1
    int grad_check = 0;
    int max_iter = 1200;
    double gtol = 1e-5;
    std::string ic = "straight"; // "ref", "straight", "boojum", "abelian", "single_c1"
    std::string out_prefix = "";
};

static const double T3[3] = {0.0, 0.5, -0.5};
static const double T8[3] = {1.0 / std::sqrt(3.0), -0.5 / std::sqrt(3.0), -0.5 / std::sqrt(3.0)};
static const double PI = 3.14159265358979323846;

inline double s_prof(double z, double w) {
    if (w <= 1e-6) return (z >= 0.0) ? 1.0 : 0.0;
    return 0.5 * (1.0 + std::tanh(z / w));
}

void solve_bulk_min(const Params& p, double s, double& f1, double& f2, double& f3, double& f0) {
    double mP = p.mPhi2_H + (p.mPhi2_Q - p.mPhi2_H) * s;
    double m0 = p.m02_H + (p.m02_Q - p.m02_H) * s;
    double es = p.eps_s * s, eI = p.eps_I * s;
    auto pot = [&](double a, double b, double c, double d) {
        double S2 = a*a + b*b + c*c;
        double S4 = a*a*a*a + b*b*b*b + c*c*c*c;
        return mP*S2 + p.lam1*S2*S2 + p.lam2*S4 + m0*d*d + p.lam0*d*d*d*d - 2*p.eps*d*a*b*c
             + es*(a*a + b*b) + eI*(a*a - b*b);
    };
    double bestV = 1e100, ba=0, bb=0, bc=0, bd=0;
    double seeds[2][4] = {{0,0,0,std::sqrt(std::max(0.0,-m0/(2*p.lam0)))},{0.8,0.8,0.8,0.4}};
    for (int sd = 0; sd < 2; ++sd) {
        double a=seeds[sd][0], b=seeds[sd][1], c=seeds[sd][2], d=seeds[sd][3], step=0.05;
        for (int it = 0; it < 2000; ++it) {
            double S2 = a*a + b*b + c*c;
            double ga = 2*(mP+es+eI)*a + 4*p.lam1*S2*a + 4*p.lam2*a*a*a - 2*p.eps*d*b*c;
            double gb = 2*(mP+es-eI)*b + 4*p.lam1*S2*b + 4*p.lam2*b*b*b - 2*p.eps*d*a*c;
            double gc = 2*mP*c + 4*p.lam1*S2*c + 4*p.lam2*c*c*c - 2*p.eps*d*a*b;
            double gd = 2*m0*d + 4*p.lam0*d*d*d - 2*p.eps*a*b*c;
            double na=std::max(0.0,a-step*ga), nb=std::max(0.0,b-step*gb), nc=std::max(0.0,c-step*gc), nd=std::max(0.0,d-step*gd);
            if (pot(na,nb,nc,nd) < pot(a,b,c,d)) { a=na;b=nb;c=nc;d=nd; step=std::min(0.15,step*1.05); }
            else { step*=0.5; if (step<1e-14) break; }
        }
        double v = pot(a,b,c,d);
        if (v < bestV) { bestV=v; ba=a; bb=b; bc=c; bd=d; }
    }
    f1=ba; f2=bb; f3=bc; f0=bd;
}

// Smooth vortex core angle and amplitude around (xc, yc)
inline double v_amp(double dx, double dy, double core = 1.0) {
    double r = std::hypot(dx, dy);
    return std::tanh(r / core);
}
inline std::complex<double> v_phase(double dx, double dy, double core = 1.0) {
    double r = std::hypot(dx, dy);
    if (r < 1e-12) return {0.0, 0.0};
    return std::complex<double>(dx / r, dy / r) * std::tanh(r / core);
}
// Vector field grad(theta) regularized with (1 - exp(-r^2/sig^2))
inline void grad_theta_reg(double dx, double dy, double sig, double& gx, double& gy) {
    double r2 = dx*dx + dy*dy;
    double fac = (r2 < 1e-12) ? (1.0 / (sig*sig)) : ((1.0 - std::exp(-r2/(sig*sig))) / r2);
    gx = -dy * fac;
    gy =  dx * fac;
}

// Variable packing per site s in 0..NS-1:
//   0,1: Re/Im Phi_1; 2,3: Re/Im Phi_2; 4,5: Re/Im Phi_3; 6,7: Re/Im phi_0
//   8,9: beta_{x,3}, beta_{x,8}; 10,11: beta_{y,3}, beta_{y,8}; 12,13: beta_{z,3}, beta_{z,8}
static constexpr int NV = 14;

int main(int argc, char** argv) {
    Params p;
    for (int k = 1; k < argc; ++k) {
        std::string a = argv[k];
        auto getd = [&]() { return std::stod(argv[++k]); };
        auto geti = [&]() { return std::stoi(argv[++k]); };
        if (a == "--Nx") p.Nx = geti();
        else if (a == "--Ny") p.Ny = geti();
        else if (a == "--Nz") p.Nz = geti();
        else if (a == "--a") p.a = getd();
        else if (a == "--w") p.w = getd();
        else if (a == "--gs") p.gs = getd();
        else if (a == "--KPhi") p.KPhi = getd();
        else if (a == "--K0") p.K0 = getd();
        else if (a == "--lam1") p.lam1 = getd();
        else if (a == "--lam2") p.lam2 = getd();
        else if (a == "--lam0") p.lam0 = getd();
        else if (a == "--eps") p.eps = getd();
        else if (a == "--eps_s") p.eps_s = getd();
        else if (a == "--eps_I") p.eps_I = getd();
        else if (a == "--mPhi2_H") p.mPhi2_H = getd();
        else if (a == "--mPhi2_Q") p.mPhi2_Q = getd();
        else if (a == "--m02_H") p.m02_H = getd();
        else if (a == "--m02_Q") p.m02_Q = getd();
        else if (a == "--kappa_H") p.kappa_H = getd();
        else if (a == "--match_rhos") p.match_rhos = geti();
        else if (a == "--compact") p.compact = geti();
        else if (a == "--bc_had") p.bc_had = geti();
        else if (a == "--bc_top_mode") p.bc_top_mode = geti();
        else if (a == "--Rv") p.Rv = getd();
        else if (a == "--L_bend") p.L_bend = getd();
        else if (a == "--pin_waist") p.pin_waist = geti();
        else if (a == "--pin_r") p.pin_r = getd();
        else if (a == "--grad_check") p.grad_check = geti();
        else if (a == "--max_iter") p.max_iter = geti();
        else if (a == "--gtol") p.gtol = getd();
        else if (a == "--ic") p.ic = argv[++k];
        else if (a == "--out") p.out_prefix = argv[++k];
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    if (p.match_rhos) {
        double v1,v2,v3,v0;
        solve_bulk_min(p, 1.0, v1,v2,v3,v0);
        double rhos_Q = p.K0 * v0*v0 + p.KPhi * (v1*v1 + v2*v2 + v3*v3) / 9.0;
        p.m02_H = -2.0 * p.lam0 * (rhos_Q / p.K0);
    }

    int Nx = p.Nx, Ny = p.Ny, Nz = p.Nz;
    int NS = Nx * Ny * Nz;
    int N = NV * NS;
    double a = p.a, inva = 1.0 / a, inva2 = 1.0 / (a * a), a3 = a * a * a;
    auto S = [&](int ix, int iy, int iz) { return (iz * Ny + iy) * Nx + ix; };
    auto X = [&](int ix) { return (ix - 0.5*(Nx - 1)) * a; };
    auto Y = [&](int iy) { return (iy - 0.5*(Ny - 1)) * a; };
    auto Z = [&](int iz) { return (iz - 0.5*(Nz - 1)) * a; };

    std::vector<double> sz(Nz), kapz(Nz), mPz(Nz), m0z(Nz), esz(Nz), eIz(Nz);
    std::vector<double> v1z(Nz), v2z(Nz), v3z(Nz), v0z(Nz);
    for (int iz = 0; iz < Nz; ++iz) {
        double z = Z(iz);
        double s = s_prof(z, p.w);
        sz[iz] = s;
        kapz[iz] = p.kappa_H + (1.0 - p.kappa_H) * s;
        mPz[iz] = p.mPhi2_H + (p.mPhi2_Q - p.mPhi2_H) * s;
        m0z[iz] = p.m02_H + (p.m02_Q - p.m02_H) * s;
        esz[iz] = p.eps_s * s;
        eIz[iz] = p.eps_I * s;
        solve_bulk_min(p, s, v1z[iz], v2z[iz], v3z[iz], v0z[iz]);
    }

    // Equilateral triangle positions of the 3 vortices
    double vx0[3], vy0[3];
    for (int c = 0; c < 3; ++c) {
        double ang = 2.0 * PI * c / 3.0;
        vx0[c] = p.Rv * std::cos(ang);
        vy0[c] = p.Rv * std::sin(ang);
    }

    // Note: gauge field target for 3 vortices at positions (px[c], py[c]):
    //   D_mu Phi_c ~ i (d_mu th_c + alpha_{mu,c}) = 0 => alpha_{mu,c} = - (d_mu th_c - (1/3) sum_k d_mu th_k)
    //   Check: sum_c alpha_{mu,c} = 0 identically!
    //   Invert alpha_{mu,c} = T3[c]*b3 + T8[c]*b8: since sum_c T3[c]^2 = 1/2, sum_c T8[c]^2 = 1/2, sum T3*T8=0:
    //   b3 = 2 * sum_c T3[c] * alpha_c,  b8 = 2 * sum_c T8[c] * alpha_c!
    auto build_config = [&](const std::string& ic_name, std::vector<double>& y) {
        y.assign(N, 0.0);
        double sig = 1.5;
        for (int iz = 0; iz < Nz; ++iz) {
            double z = Z(iz);
            double vbulk[3] = {v1z[iz], v2z[iz], v3z[iz]};
            double v0 = v0z[iz];
            double px[3], py[3];
            if (ic_name == "single_c1") {
                px[0] = 0.0; py[0] = 0.0;
                px[1] = 1e6; py[1] = 1e6;
                px[2] = 1e6; py[2] = 1e6;
            } else if (ic_name == "boojum") {
                double frac = 1.0 - std::exp(- (z*z) / (p.L_bend * p.L_bend));
                // Match exactly at z = +-Lz via rescale, with waist radius pin_r at z=0
                double ftop = 1.0 - std::exp(- (Z(Nz-1)*Z(Nz-1)) / (p.L_bend * p.L_bend));
                double rfac = (ftop > 1e-6) ? (frac / ftop) : frac;
                double rw = (p.pin_waist ? p.pin_r : 0.0);
                double rad = rw + (p.Rv - rw) * rfac;
                for (int c = 0; c < 3; ++c) { px[c] = rad * std::cos(2*PI*c/3.0); py[c] = rad * std::sin(2*PI*c/3.0); }
            } else if (ic_name == "abelian") {
                if (z <= 0.0) {
                    // Pinch hadronic vortices to (0,0) at z=0
                    double fbot = 1.0 - std::exp(- (Z(0)*Z(0)) / (p.L_bend * p.L_bend));
                    double frac = (1.0 - std::exp(- (z*z) / (p.L_bend * p.L_bend))) / std::max(1e-6, fbot);
                    for (int c = 0; c < 3; ++c) { px[c] = vx0[c] * frac; py[c] = vy0[c] * frac; }
                } else if (p.bc_top_mode == 1) {
                    for (int c = 0; c < 3; ++c) { px[c] = 0.0; py[c] = 0.0; }
                } else {
                    // Stay as Abelian vortex up to 0.5*Lz, then split to match top BC!
                    double zs = 0.5 * Z(Nz-1);
                    double frac = (z <= zs) ? 0.0 : ((z - zs) / std::max(1e-6, Z(Nz-1) - zs));
                    for (int c = 0; c < 3; ++c) { px[c] = vx0[c] * frac; py[c] = vy0[c] * frac; }
                }
            } else { // "straight" or "ref"
                for (int c = 0; c < 3; ++c) { px[c] = vx0[c]; py[c] = vy0[c]; }
            }
            for (int iy = 0; iy < Ny; ++iy) {
                double yy = Y(iy);
                for (int ix = 0; ix < Nx; ++ix) {
                    double xx = X(ix);
                    int s = S(ix, iy, iz);
                    if (ic_name == "ref") {
                        for (int c = 0; c < 3; ++c) y[2*c*NS + s] = vbulk[c];
                        y[6*NS + s] = v0;
                        continue;
                    }
                    std::complex<double> p0(1.0, 0.0);
                    int nc = (ic_name == "single_c1") ? 1 : 3;
                    for (int c = 0; c < 3; ++c) {
                        std::complex<double> pc = (c < nc) ? v_phase(xx - px[c], yy - py[c], 1.1) : std::complex<double>(1.0, 0.0);
                        y[2*c*NS + s] = vbulk[c] * pc.real();
                        y[(2*c+1)*NS + s] = vbulk[c] * pc.imag();
                        if (c < nc) p0 *= pc;
                    }
                    y[6*NS + s] = v0 * p0.real();
                    y[7*NS + s] = v0 * p0.imag();
                    // Initial gauge links (midpoints for mu=0,1; mu=2 is 0)
                    bool zero_g = (p.bc_had == 0 && iz == 0) || (p.bc_had == 2 && z <= 0.0) || (z <= 0.0 && ic_name != "ref" && p.kappa_H >= 0.99);
                    if (ic_name == "straight" && z <= 0.0) zero_g = true;
                    if (!zero_g && vbulk[0] + vbulk[1] + vbulk[2] > 1e-4) {
                        double gtx[3]={0,0,0}, gty[3]={0,0,0};
                        for (int c = 0; c < nc; ++c) {
                            grad_theta_reg(xx + 0.5*a - px[c], yy - py[c], sig, gtx[c], gty[c]);
                        }
                        double meanx = (gtx[0]+gtx[1]+gtx[2])/3.0;
                        double alx[3] = {-(gtx[0]-meanx)*a, -(gtx[1]-meanx)*a, -(gtx[2]-meanx)*a};
                        if (ic_name == "abelian" && z <= 0.5*Z(Nz-1)) { alx[0]=alx[1]=alx[2]=0.0; }
                        y[8*NS + s] = 2.0 * (T3[0]*alx[0] + T3[1]*alx[1] + T3[2]*alx[2]);
                        y[9*NS + s] = 2.0 * (T8[0]*alx[0] + T8[1]*alx[1] + T8[2]*alx[2]);

                        double gx2[3]={0,0,0}, gy2[3]={0,0,0};
                        for (int c = 0; c < nc; ++c) {
                            grad_theta_reg(xx - px[c], yy + 0.5*a - py[c], sig, gx2[c], gy2[c]);
                        }
                        double meany = (gy2[0]+gy2[1]+gy2[2])/3.0;
                        double aly[3] = {-(gy2[0]-meany)*a, -(gy2[1]-meany)*a, -(gy2[2]-meany)*a};
                        if (ic_name == "abelian" && z <= 0.5*Z(Nz-1)) { aly[0]=aly[1]=aly[2]=0.0; }
                        y[10*NS + s] = 2.0 * (T3[0]*aly[0] + T3[1]*aly[1] + T3[2]*aly[2]);
                        y[11*NS + s] = 2.0 * (T8[0]*aly[0] + T8[1]*aly[1] + T8[2]*aly[2]);
                    }
                }
            }
        }
    };

    // Build boundary values from straight (exact asymptotic 3-vortex state at top/bottom/sides)
    std::vector<double> x_bc, x;
    std::string bc_ic = (p.ic == "ref") ? "ref" : (p.ic == "single_c1" ? "single_c1" : "straight");
    build_config(bc_ic, x_bc);
    // Actually for bc_had == 1 (Neumann), gauge links at z = -Lz are free!
    // Build initial state from p.ic:
    build_config(p.ic, x);
    // If bc_top_mode == 1 and ic == abelian, top face uses abelian (0,0)
    if (p.ic == "abelian" && p.bc_top_mode == 1) x_bc = x;

    // Mask fixed DOFs: side walls (ix=0,Nx-1,iy=0,Ny-1) fixed scalars to x_bc (and links on outer wall free/Dirichlet);
    // bottom face (iz=0) scalars fixed to x_bc; top face (iz=Nz-1) scalars fixed to x_bc;
    // gauge links at iz=0 fixed to 0 for bc_had==0, free for bc_had==1; gauge links for z<=0 fixed to 0 for bc_had==2!
    // gauge links at iz=Nz-1: fixed to x_bc (or free for Neumann). Fix x_bc to avoid twisting top boundary!
    std::vector<unsigned char> fixed(N, 0);
    // First overwrite top/bottom/side scalars with x_bc so all ICs share IDENTICAL Dirichlet boundary conditions!
    auto copy_site_scalars = [&](int s) {
        for (int v = 0; v < 8; ++v) { x[v*NS + s] = x_bc[v*NS + s]; fixed[v*NS + s] = 1; }
    };
    auto fix_site_links = [&](int s, bool to_zero) {
        for (int v = 8; v < 14; ++v) {
            if (to_zero) x[v*NS + s] = 0.0;
            else x[v*NS + s] = x_bc[v*NS + s];
            fixed[v*NS + s] = 1;
        }
    };
    for (int iz = 0; iz < Nz; ++iz) {
        double z = Z(iz);
        for (int iy = 0; iy < Ny; ++iy) {
            for (int ix = 0; ix < Nx; ++ix) {
                int s = S(ix, iy, iz);
                bool side = (ix == 0 || ix == Nx-1 || iy == 0 || iy == Ny-1);
                bool bot = (iz == 0);
                bool top = (iz == Nz-1);
                if (side) {
                    copy_site_scalars(s);
                    // Also fix gauge links on outer side boundary to x_bc (zero net color flux through box!)
                    // Wait: on side wall, if bc_had==0 and bot, keep 0; for z>0, exact far-field decay!
                    // Leave alpha_z free on side wall? No, fix alpha_z=0 so radial sheet can only decay; wait:
                    // Fix beta_x, beta_y, beta_z = 0 ONLY at R -> inf; for finite box, fixing them to x_bc sets exact 3-vortex asymptotic B_z=0 on side!
                    if (p.bc_had == 2 && z <= 0.0) fix_site_links(s, true);
                    else if (p.bc_had == 0 && bot) fix_site_links(s, true);
                    else if (p.bc_had == 1 && bot) { /* free */ }
                    else {
                        // Allow z-links (12,13) to relax? No, fix x,y links to x_bc on top/side, keep z=0 on side -> B_r vanishes smoothly on far side if R >> d_v
                        fix_site_links(s, z < 0.0 && p.ic != "ref");
                    }
                }
                if (bot) {
                    copy_site_scalars(s);
                    if (p.bc_had == 0 || p.bc_had == 2) fix_site_links(s, true);
                    // For bc_had == 1: leave gauge links at iz=0 FREE (natural Neumann B_r = 0!)
                }
                if (top) {
                    copy_site_scalars(s);
                    // Fix x,y links on top face to x_bc so top CFL vortices carry exact quantized flux!
                    for (int v = 8; v < 12; ++v) { x[v*NS + s] = x_bc[v*NS + s]; fixed[v*NS + s] = 1; }
                    // z-links at iz=Nz-1 aren't used anyway
                    fixed[12*NS + s] = 1; fixed[13*NS + s] = 1;
                }
                if (p.bc_had == 2 && z <= 0.0) {
                    fix_site_links(s, true);
                }
                // Unused boundary links at ix=Nx-1 (mu=0), iy=Ny-1 (mu=1), iz=Nz-1 (mu=2)
                if (ix == Nx-1) { fixed[8*NS+s]=1; fixed[9*NS+s]=1; }
                if (iy == Ny-1) { fixed[10*NS+s]=1; fixed[11*NS+s]=1; }
                if (iz == Nz-1) { fixed[12*NS+s]=1; fixed[13*NS+s]=1; }
            }
        }
    }

    // Optional waist pin for constrained boojum energy vs r_waist curve E(r_waist)!
    // pin_waist==1: pin single core site to 0 (soft pin)
    // pin_waist==2: pin 3x3 patch around each vortex core on z=0
    // pin_waist==3: TRUE topological winding lock on the CFL-side plane z = +a (iz = Nz/2 + 1)
    //   using fixed nonzero unit-winding ring around pin_r*(cos th_c, sin th_c)! Impossible to slip!
    if (p.pin_waist == 3 && p.ic == "boojum") {
        int izp = Nz / 2 + 1;
        double vlist[3] = {v1z[izp], v2z[izp], v3z[izp]};
        // Only lock Phi_1, Phi_2, Phi_3 (leaving phi0 & gauge fields completely FREE!)
        int rad = 1;
        for (int c = 0; c < 3; ++c) {
            double vp = std::max(0.35, vlist[c]);
            double ang = 2.0 * PI * c / 3.0;
            double cx = (p.pin_r <= 1e-6) ? 0.0 : p.pin_r * std::cos(ang);
            double cy = (p.pin_r <= 1e-6) ? 0.0 : p.pin_r * std::sin(ang);
            int ix0 = std::clamp((int)std::round(0.5*(Nx-1) + cx/a), 1+rad, Nx-2-rad);
            int iy0 = std::clamp((int)std::round(0.5*(Ny-1) + cy/a), 1+rad, Ny-2-rad);
            for (int dy = -rad; dy <= rad; ++dy) for (int dx = -rad; dx <= rad; ++dx) {
                int sc = S(ix0 + dx, iy0 + dy, izp);
                std::complex<double> pc = v_phase(X(ix0+dx) - cx, Y(iy0+dy) - cy, 0.9);
                x[2*c*NS + sc] = vp * pc.real();
                x[(2*c+1)*NS + sc] = vp * pc.imag();
                fixed[2*c*NS + sc] = 1;
                fixed[(2*c+1)*NS + sc] = 1;
            }
        }
    } else if (p.pin_waist && p.ic == "boojum") {
        int iz0 = Nz / 2;
        if (p.pin_r <= 1e-6) {
            int ix0 = Nx / 2, iy0 = Ny / 2;
            int rad = (p.pin_waist == 2) ? 1 : 0;
            for (int dy = -rad; dy <= rad; ++dy) for (int dx = -rad; dx <= rad; ++dx) {
                int s0 = S(ix0 + dx, iy0 + dy, iz0);
                for (int v = 0; v < 8; ++v) fixed[v*NS + s0] = 1; // keep exact x init (v_phase at origin)!
            }
        } else {
            int rad = (p.pin_waist == 2) ? 1 : 0;
            for (int c = 0; c < 3; ++c) {
                double ang = 2.0 * PI * c / 3.0;
                int ix0 = std::clamp((int)std::round(0.5*(Nx-1) + p.pin_r*std::cos(ang)/a), 1+rad, Nx-2-rad);
                int iy0 = std::clamp((int)std::round(0.5*(Ny-1) + p.pin_r*std::sin(ang)/a), 1+rad, Ny-2-rad);
                for (int dy = -rad; dy <= rad; ++dy) for (int dx = -rad; dx <= rad; ++dx) {
                    int sc = S(ix0 + dx, iy0 + dy, iz0);
                    fixed[2*c*NS + sc] = 1; fixed[(2*c+1)*NS + sc] = 1;
                    if (p.pin_waist == 2) { fixed[6*NS + sc] = 1; fixed[7*NS + sc] = 1; }
                }
            }
        }
    }
    if (p.pin_waist && p.ic == "abelian") {
        int ix0 = Nx / 2, iy0 = Ny / 2;
        int iz_top = (p.bc_top_mode == 1) ? Nz - 1 : (Nz / 2 + (Nz / 4));
        for (int iz = Nz / 2; iz <= iz_top; ++iz) {
            int s0 = S(ix0, iy0, iz);
            for (int v = 0; v < 8; ++v) { x[v*NS + s0] = 0.0; fixed[v*NS + s0] = 1; }
        }
    }

    auto eval = [&](const std::vector<double>& y, std::vector<double>& gr,
                    double* out_Eg=nullptr, double* out_Ek=nullptr, double* out_Ep=nullptr, double* out_maxF=nullptr) {
        gr.assign(N, 0.0);
        double Eg = 0.0, Ek = 0.0, Ep = 0.0;
        double maxF = 0.0;
        double invg2a = 1.0 / (p.gs * p.gs * a); // a^3 * (1/(g_s^2 a^4)) = 1/(g_s^2 a)
        double KPa = p.KPhi * a;                  // a^3 * KPhi / a^2 = KPhi * a
        double K0a = p.K0 * a;

        // 1. Potential + covariant hopping
        for (int iz = 0; iz < Nz; ++iz) {
            double mP = mPz[iz], m0 = m0z[iz], es = esz[iz], eI = eIz[iz];
            for (int iy = 0; iy < Ny; ++iy) {
                for (int ix = 0; ix < Nx; ++ix) {
                    int s = S(ix, iy, iz);
                    double pr[3], pi[3];
                    for (int c = 0; c < 3; ++c) { pr[c] = y[2*c*NS + s]; pi[c] = y[(2*c+1)*NS + s]; }
                    double q0r = y[6*NS + s], q0i = y[7*NS + s];
                    double n1 = pr[0]*pr[0]+pi[0]*pi[0], n2 = pr[1]*pr[1]+pi[1]*pi[1], n3 = pr[2]*pr[2]+pi[2]*pi[2];
                    double S2 = n1+n2+n3, S4 = n1*n1+n2*n2+n3*n3, n0 = q0r*q0r+q0i*q0i;
                    // det(Phi) = Phi_1 Phi_2 Phi_3
                    double d12r = pr[0]*pr[1]-pi[0]*pi[1], d12i = pr[0]*pi[1]+pi[0]*pr[1];
                    double detr = d12r*pr[2]-d12i*pi[2], deti = d12r*pi[2]+d12i*pr[2];
                    double lock = q0r*detr + q0i*deti; // Re(phi0^* det Phi)
                    double V = mP*S2 + p.lam1*S2*S2 + p.lam2*S4 + m0*n0 + p.lam0*n0*n0 - 2.0*p.eps*lock
                             + es*(n1+n2) + eI*(n1-n2);
                    Ep += V * a3;
                    double c0m = 2*(mP + es + eI) + 4*p.lam1*S2 + 4*p.lam2*n1;
                    double c1m = 2*(mP + es - eI) + 4*p.lam1*S2 + 4*p.lam2*n2;
                    double c2m = 2*mP + 4*p.lam1*S2 + 4*p.lam2*n3;
                    // d(-2 eps Re(phi0^* Phi1 Phi2 Phi3))/dPhi1* = -2 eps phi0 Phi2* Phi3*
                    auto dlock = [&](int c1, int c2, int c3) {
                        double t_r = pr[c2]*pr[c3]-pi[c2]*pi[c3], t_i = pr[c2]*pi[c3]+pi[c2]*pr[c3];
                        // phi0 * conj(t)
                        double grr = -2.0*p.eps * (q0r*t_r + q0i*t_i);
                        double gii = -2.0*p.eps * (q0i*t_r - q0r*t_i);
                        gr[2*c1*NS + s] += grr * a3;
                        gr[(2*c1+1)*NS + s] += gii * a3;
                    };
                    gr[0*NS+s] += c0m*pr[0]*a3; gr[1*NS+s] += c0m*pi[0]*a3;
                    gr[2*NS+s] += c1m*pr[1]*a3; gr[3*NS+s] += c1m*pi[1]*a3;
                    gr[4*NS+s] += c2m*pr[2]*a3; gr[5*NS+s] += c2m*pi[2]*a3;
                    dlock(0,1,2); dlock(1,2,0); dlock(2,0,1);
                    double c00 = 2*m0 + 4*p.lam0*n0;
                    gr[6*NS+s] += (c00*q0r - 2.0*p.eps*detr) * a3;
                    gr[7*NS+s] += (c00*q0i - 2.0*p.eps*deti) * a3;

                    // Hopping along mu = 0(x), 1(y), 2(z)
                    int nbr[3] = {ix < Nx-1 ? S(ix+1,iy,iz) : -1,
                                  iy < Ny-1 ? S(ix,iy+1,iz) : -1,
                                  iz < Nz-1 ? S(ix,iy,iz+1) : -1};
                    for (int mu = 0; mu < 3; ++mu) {
                        int sn = nbr[mu];
                        if (sn < 0) continue;
                        double b3 = y[(8+2*mu)*NS + s];
                        double b8 = y[(9+2*mu)*NS + s];
                        double db3 = 0.0, db8 = 0.0;
                        for (int c = 0; c < 3; ++c) {
                            double al = T3[c]*b3 + T8[c]*b8;
                            double ca = std::cos(al), sa = std::sin(al);
                            double nr = y[2*c*NS + sn], ni = y[(2*c+1)*NS + sn];
                            double ur = ca*nr - sa*ni, ui = sa*nr + ca*ni;
                            double dr = ur - pr[c], di = ui - pi[c];
                            Ek += KPa * (dr*dr + di*di);
                            double gdr = 2.0 * KPa * dr, gdi = 2.0 * KPa * di;
                            gr[2*c*NS + s] -= gdr; gr[(2*c+1)*NS + s] -= gdi;
                            // d(ur,ui)/d(nr,ni)
                            gr[2*c*NS + sn] += ca*gdr + sa*gdi;
                            gr[(2*c+1)*NS + sn] += -sa*gdr + ca*gdi;
                            // d(ur,ui)/dal = (-ui, ur)
                            double dal = -ui*gdr + ur*gdi;
                            db3 += dal * T3[c]; db8 += dal * T8[c];
                        }
                        gr[(8+2*mu)*NS + s] += db3;
                        gr[(9+2*mu)*NS + s] += db8;
                        // phi0 neutral hopping
                        double dr0 = y[6*NS+sn] - q0r, di0 = y[7*NS+sn] - q0i;
                        Ek += K0a * (dr0*dr0 + di0*di0);
                        double g0r = 2.0*K0a*dr0, g0i = 2.0*K0a*di0;
                        gr[6*NS+s] -= g0r; gr[7*NS+s] -= g0i;
                        gr[6*NS+sn] += g0r; gr[7*NS+sn] += g0i;
                    }
                }
            }
        }

        // 2. Plaquettes: (mu,nu) = (0,1), (0,2), (1,2)
        for (int iz = 0; iz < Nz; ++iz) {
            for (int iy = 0; iy < Ny; ++iy) {
                for (int ix = 0; ix < Nx; ++ix) {
                    int s = S(ix, iy, iz);
                    auto add_plaq = [&](int mu, int nu, int sm, int sn, double kap_p) {
                        double F3 = y[(8+2*mu)*NS+s] + y[(8+2*nu)*NS+sm] - y[(8+2*mu)*NS+sn] - y[(8+2*nu)*NS+s];
                        double F8 = y[(9+2*mu)*NS+s] + y[(9+2*nu)*NS+sm] - y[(9+2*mu)*NS+sn] - y[(9+2*nu)*NS+s];
                        double dF3 = 0.0, dF8 = 0.0;
                        double wt = kap_p * invg2a;
                        for (int c = 0; c < 3; ++c) {
                            double Fc = T3[c]*F3 + T8[c]*F8;
                            if (std::abs(Fc) > maxF) maxF = std::abs(Fc);
                            double ep, dp;
                            if (p.compact) { ep = 1.0 - std::cos(Fc); dp = std::sin(Fc); }
                            else           { ep = 0.5 * Fc * Fc;      dp = Fc; }
                            Eg += wt * ep;
                            dF3 += wt * dp * T3[c];
                            dF8 += wt * dp * T8[c];
                        }
                        gr[(8+2*mu)*NS+s]  += dF3; gr[(9+2*mu)*NS+s]  += dF8;
                        gr[(8+2*nu)*NS+sm] += dF3; gr[(9+2*nu)*NS+sm] += dF8;
                        gr[(8+2*mu)*NS+sn] -= dF3; gr[(9+2*mu)*NS+sn] -= dF8;
                        gr[(8+2*nu)*NS+s]  -= dF3; gr[(9+2*nu)*NS+s]  -= dF8;
                    };
                    if (ix < Nx-1 && iy < Ny-1) add_plaq(0, 1, S(ix+1,iy,iz), S(ix,iy+1,iz), kapz[iz]);
                    if (ix < Nx-1 && iz < Nz-1) add_plaq(0, 2, S(ix+1,iy,iz), S(ix,iy,iz+1), 0.5*(kapz[iz]+kapz[iz+1]));
                    if (iy < Ny-1 && iz < Nz-1) add_plaq(1, 2, S(ix,iy+1,iz), S(ix,iy,iz+1), 0.5*(kapz[iz]+kapz[iz+1]));
                }
            }
        }
        for (int k = 0; k < N; ++k) if (fixed[k]) gr[k] = 0.0;
        if (out_Eg) *out_Eg = Eg;
        if (out_Ek) *out_Ek = Ek;
        if (out_Ep) *out_Ep = Ep;
        if (out_maxF) *out_maxF = maxF;
        return Eg + Ek + Ep;
    };

    // Optional finite-difference gradient check
    if (p.grad_check) {
        std::vector<double> gc;
        eval(x, gc);
        double max_rel = 0.0;
        double hh = 1e-6;
        int checked = 0;
        for (int ix = Nx/2 - 2; ix <= Nx/2 + 2; ix += 2)
          for (int iy = Ny/2 - 2; iy <= Ny/2 + 2; iy += 2)
            for (int iz = Nz/2 - 2; iz <= Nz/2 + 2; iz += 4)
              for (int v = 0; v < NV; ++v) {
                int k = v*NS + S(ix,iy,iz);
                if (fixed[k]) continue;
                std::vector<double> xp = x, xm = x, dum;
                xp[k] += hh; xm[k] -= hh;
                double fp = eval(xp, dum), fm = eval(xm, dum);
                double fd = (fp - fm) / (2.0 * hh);
                double rel = std::abs(fd - gc[k]) / std::max(1.0, std::abs(fd));
                if (rel > 1e-6) std::cout << "  FAIL ix="<<ix<<" iy="<<iy<<" iz="<<iz<<" v="<<v<<" fd="<<fd<<" gc="<<gc[k]<<" rel="<<rel<<"\n";
                if (rel > max_rel) max_rel = rel;
                checked++;
              }
        std::cout << "GRAD_CHECK checked=" << checked << " max_rel_err=" << max_rel << "\n";
        return 0;
    }

    // Jacobi-preconditioned L-BFGS
    std::vector<double> sc(N, 1.0);
    for (int iz = 0; iz < Nz; ++iz) {
        double kap = kapz[iz];
        double h_sc = std::max(1e-6, 2.0 * a * (6.0 * p.KPhi + 2.0 * a * a));
        double h_0  = std::max(1e-6, 2.0 * a * (6.0 * p.K0 + 2.0 * a * a));
        double h_g  = std::max(1e-6, 4.0 * kap / (p.gs * p.gs * a) + 2.0 * a * p.KPhi * 0.5);
        for (int iy = 0; iy < Ny; ++iy) for (int ix = 0; ix < Nx; ++ix) {
            int s = S(ix, iy, iz);
            for (int v = 0; v < 6; ++v) sc[v*NS + s] = 1.0 / std::sqrt(h_sc);
            sc[6*NS + s] = 1.0 / std::sqrt(h_0);
            sc[7*NS + s] = 1.0 / std::sqrt(h_0);
            for (int v = 8; v < 14; ++v) sc[v*NS + s] = 1.0 / std::sqrt(h_g);
        }
    }
    const int M = 10;
    std::vector<std::vector<double>> svec(M), yvec(M);
    std::vector<double> rho(M, 0.0);
    int head = 0, used = 0;
    std::vector<double> g(N, 0.0);
    double Eg=0, Ek=0, Ep=0, maxF=0;
    double f = eval(x, g, &Eg, &Ek, &Ep, &maxF);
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
        for (int ls = 0; ls < 30; ++ls) {
            for (int i = 0; i < N; ++i) xn[i] = x[i] + step * d[i];
            fn = eval(xn, gn, &Eg, &Ek, &Ep, &maxF);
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
    eval(x, g, &Eg, &Ek, &Ep, &maxF);

    // Measure effective vortex position via exact plaquette phase-winding vorticity!
    auto measure_pos = [&](int iz, int field_idx, double v_ref, double& cx, double& cy, double& r_avg) {
        (void)v_ref;
        auto wrap = [](double th) {
            while (th > PI) th -= 2*PI;
            while (th < -PI) th += 2*PI;
            return th;
        };
        auto phase = [&](int ix, int iy) {
            int s = S(ix, iy, iz);
            return std::atan2(x[(2*field_idx+1)*NS+s], x[2*field_idx*NS+s]);
        };
        double wsum = 0.0, sx = 0.0, sy = 0.0;
        for (int iy = 1; iy < Ny-2; ++iy) {
            for (int ix = 1; ix < Nx-2; ++ix) {
                double p00 = phase(ix,iy), p10 = phase(ix+1,iy), p11 = phase(ix+1,iy+1), p01 = phase(ix,iy+1);
                double w = wrap(p10-p00) + wrap(p11-p10) + wrap(p01-p11) + wrap(p00-p01);
                if (w > 1.5*PI) {
                    double px = 0.5*(X(ix)+X(ix+1)), py = 0.5*(Y(iy)+Y(iy+1));
                    if (field_idx < 3) {
                        // Match closest vortex to sector of c
                        wsum += 1.0; sx += px; sy += py;
                    } else {
                        wsum += 1.0; sx += px; sy += py;
                    }
                }
            }
        }
        if (wsum > 0.5) { cx = sx/wsum; cy = sy/wsum; r_avg = std::hypot(cx, cy); }
        else { cx=0; cy=0; r_avg=-1.0; }
    };
    auto measure_phi0_mean_r = [&](int iz) {
        auto wrap = [](double th) {
            while (th > PI) th -= 2*PI;
            while (th < -PI) th += 2*PI;
            return th;
        };
        auto phase = [&](int ix, int iy) {
            int s = S(ix, iy, iz);
            return std::atan2(x[7*NS+s], x[6*NS+s]);
        };
        double wsum = 0.0, sr = 0.0;
        for (int iy = 1; iy < Ny-2; ++iy) {
            for (int ix = 1; ix < Nx-2; ++ix) {
                double p00 = phase(ix,iy), p10 = phase(ix+1,iy), p11 = phase(ix+1,iy+1), p01 = phase(ix,iy+1);
                double w = wrap(p10-p00) + wrap(p11-p10) + wrap(p01-p11) + wrap(p00-p01);
                if (w > 1.5*PI) {
                    double px = 0.5*(X(ix)+X(ix+1)), py = 0.5*(Y(iy)+Y(iy+1));
                    wsum += 1.0; sr += std::hypot(px, py);
                }
            }
        }
        return (wsum > 0.5) ? (sr / wsum) : -1.0;
    };

    // Total B_z^8 energy in z < 0 vs z in [0, 3] vs z > 3, plus flux B_z^8 on plane z = +Lz/2
    double Eg_had = 0.0, Eg_iface = 0.0, Eg_cfl = 0.0;
    double abs_Bz8_iface = 0.0, abs_Bz8_cfl = 0.0, abs_Br8_iface = 0.0;
    double max_divB = 0.0;
    for (int iz = 0; iz < Nz-1; ++iz) {
        double z = Z(iz);
        for (int iy = 0; iy < Ny-1; ++iy) {
            for (int ix = 0; ix < Nx-1; ++ix) {
                int s = S(ix, iy, iz);
                double Fz8 = x[9*NS+s] + x[11*NS+S(ix+1,iy,iz)] - x[9*NS+S(ix,iy+1,iz)] - x[11*NS+s];
                double Fy8 = x[9*NS+s] + x[13*NS+S(ix+1,iy,iz)] - x[9*NS+S(ix,iy,iz+1)] - x[13*NS+s];
                double Fx8 = x[11*NS+s] + x[13*NS+S(ix,iy+1,iz)] - x[11*NS+S(ix,iy,iz+1)] - x[13*NS+s];
                double Fz3 = x[8*NS+s] + x[10*NS+S(ix+1,iy,iz)] - x[8*NS+S(ix,iy+1,iz)] - x[10*NS+s];
                double Fy3 = x[8*NS+s] + x[12*NS+S(ix+1,iy,iz)] - x[8*NS+S(ix,iy,iz+1)] - x[12*NS+s];
                double Fx3 = x[10*NS+s] + x[12*NS+S(ix,iy+1,iz)] - x[10*NS+S(ix,iy,iz+1)] - x[12*NS+s];
                double e8 = 0.5 * (Fz8*Fz8 + Fy8*Fy8 + Fx8*Fx8 + Fz3*Fz3 + Fy3*Fy3 + Fx3*Fx3) * 0.5 * kapz[iz] / (p.gs*p.gs*a);
                if (z < -0.5) Eg_had += e8;
                else if (z <= 2.5) Eg_iface += e8;
                else Eg_cfl += e8;
                if (std::abs(z - 0.5*a) < 0.6*a) {
                    abs_Bz8_iface += std::abs(Fz8) / p.gs;
                    abs_Br8_iface += std::hypot(Fx8, Fy8) / p.gs;
                }
                if (std::abs(z - 0.6*Z(Nz-1)) < 0.6*a) abs_Bz8_cfl += std::abs(Fz8) / p.gs;
                // Check div B = 0 on cube (ix,iy,iz)
                if (ix < Nx-2 && iy < Ny-2 && iz < Nz-2) {
                    auto fxy = [&](int i,int j,int k){ int q=S(i,j,k); return x[9*NS+q]+x[11*NS+S(i+1,j,k)]-x[9*NS+S(i,j+1,k)]-x[11*NS+q]; };
                    auto fxz = [&](int i,int j,int k){ int q=S(i,j,k); return x[9*NS+q]+x[13*NS+S(i+1,j,k)]-x[9*NS+S(i,j,k+1)]-x[13*NS+q]; };
                    auto fyz = [&](int i,int j,int k){ int q=S(i,j,k); return x[11*NS+q]+x[13*NS+S(i,j+1,k)]-x[11*NS+S(i,j,k+1)]-x[13*NS+q]; };
                    double div = (fxy(ix,iy,iz+1)-fxy(ix,iy,iz)) - (fxz(ix,iy+1,iz)-fxz(ix,iy,iz)) + (fyz(ix+1,iy,iz)-fyz(ix,iy,iz));
                    max_divB = std::max(max_divB, std::abs(div));
                }
            }
        }
    }

    // Measure vortex 1 radial position at several z slices
    double r1_mid = 0, r1_z1 = 0, r1_z2 = 0, r1_ztop = 0, cx, cy;
    int iz_mid = Nz/2;
    int iz_z1 = std::min(Nz-2, iz_mid + (int)std::round(1.5/a));
    int iz_z2 = std::min(Nz-2, iz_mid + (int)std::round(3.5/a));
    int iz_zt = std::min(Nz-2, Nz - 3);
    measure_pos(iz_mid, 0, v1z[iz_mid], cx, cy, r1_mid);
    measure_pos(iz_z1,  0, v1z[iz_z1],  cx, cy, r1_z1);
    measure_pos(iz_z2,  0, v1z[iz_z2],  cx, cy, r1_z2);
    measure_pos(iz_zt,  0, v1z[iz_zt],  cx, cy, r1_ztop);

    std::cout << std::setprecision(10) << "{"
              << "\"ic\":\"" << p.ic << "\",\"Nx\":" << Nx << ",\"Ny\":" << Ny << ",\"Nz\":" << Nz
              << ",\"a\":" << a << ",\"w\":" << p.w << ",\"gs\":" << p.gs << ",\"eps\":" << p.eps
              << ",\"kappa_H\":" << p.kappa_H << ",\"bc_had\":" << p.bc_had
              << ",\"compact\":" << p.compact << ",\"pin_waist\":" << p.pin_waist
              << ",\"Rv\":" << p.Rv << ",\"dv\":" << (std::sqrt(3.0)*p.Rv)
              << ",\"E\":" << f << ",\"Eg\":" << Eg << ",\"Ek\":" << Ek << ",\"Ep\":" << Ep
              << ",\"Eg_had\":" << Eg_had << ",\"Eg_iface\":" << Eg_iface << ",\"Eg_cfl\":" << Eg_cfl
              << ",\"abs_Bz8_iface\":" << abs_Bz8_iface << ",\"abs_Br8_iface\":" << abs_Br8_iface
              << ",\"abs_Bz8_cfl\":" << abs_Bz8_cfl
              << ",\"r1_mid\":" << r1_mid << ",\"r1_z15\":" << r1_z1 << ",\"r1_z35\":" << r1_z2 << ",\"r1_ztop\":" << r1_ztop
              << ",\"maxF\":" << maxF << ",\"max_divB\":" << max_divB
              << ",\"gnorm\":" << gnorm << ",\"iters\":" << it
              << "}\n";

    if (!p.out_prefix.empty()) {
        std::ofstream os(p.out_prefix + "_profile.csv");
        os << std::setprecision(8) << "z,r1,r2,r3,r_phi0,phi0_00,Phi1_00,Eg_z,Bz8_abs_z,Br8_abs_z\n";
        for (int iz = 0; iz < Nz-1; ++iz) {
            double c1x,c1y,r1,c2x,c2y,r2,c3x,c3y,r3;
            measure_pos(iz, 0, v1z[iz], c1x, c1y, r1);
            measure_pos(iz, 1, v2z[iz], c2x, c2y, r2);
            measure_pos(iz, 2, v3z[iz], c3x, c3y, r3);
            double r0m = measure_phi0_mean_r(iz);
            int s0 = S(Nx/2, Ny/2, iz);
            double p0a = std::hypot(x[6*NS+s0], x[7*NS+s0]);
            double p1a = std::hypot(x[0*NS+s0], x[1*NS+s0]);
            double Egz = 0, bz8 = 0, br8 = 0;
            for (int iy = 0; iy < Ny-1; ++iy) for (int ix = 0; ix < Nx-1; ++ix) {
                int s = S(ix,iy,iz);
                double Fz8 = x[9*NS+s] + x[11*NS+S(ix+1,iy,iz)] - x[9*NS+S(ix,iy+1,iz)] - x[11*NS+s];
                double Fy8 = x[9*NS+s] + x[13*NS+S(ix+1,iy,iz)] - x[9*NS+S(ix,iy,iz+1)] - x[13*NS+s];
                double Fx8 = x[11*NS+s] + x[13*NS+S(ix,iy+1,iz)] - x[11*NS+S(ix,iy,iz+1)] - x[13*NS+s];
                double Fz3 = x[8*NS+s] + x[10*NS+S(ix+1,iy,iz)] - x[8*NS+S(ix,iy+1,iz)] - x[10*NS+s];
                double Fy3 = x[8*NS+s] + x[12*NS+S(ix+1,iy,iz)] - x[8*NS+S(ix,iy,iz+1)] - x[12*NS+s];
                double Fx3 = x[10*NS+s] + x[12*NS+S(ix,iy+1,iz)] - x[10*NS+S(ix,iy,iz+1)] - x[12*NS+s];
                Egz += 0.25 * (Fz8*Fz8 + Fy8*Fy8 + Fx8*Fx8 + Fz3*Fz3 + Fy3*Fy3 + Fx3*Fx3) * kapz[iz] / (p.gs*p.gs*a);
                bz8 += std::abs(Fz8) / p.gs;
                br8 += std::hypot(Fx8, Fy8) / p.gs;
            }
            os << Z(iz) << "," << r1 << "," << r2 << "," << r3 << "," << r0m << "," << p0a << "," << p1a << ","
               << Egz << "," << bz8 << "," << br8 << "\n";
        }
        // Also dump slice y = 0 (x-z plane) and z = +0.5*a (interface plane)
        std::ofstream os2(p.out_prefix + "_slice_xz.csv");
        os2 << std::setprecision(7) << "x,z,Phi1,Phi2,Phi3,phi0,Bz8,Bx8\n";
        int iy0 = Ny / 2;
        for (int iz = 0; iz < Nz-1; ++iz) for (int ix = 0; ix < Nx-1; ++ix) {
            int s = S(ix, iy0, iz);
            double Fz8 = x[9*NS+s] + x[11*NS+S(ix+1,iy0,iz)] - x[9*NS+S(ix,iy0+1,iz)] - x[11*NS+s];
            double Fy8 = x[9*NS+s] + x[13*NS+S(ix+1,iy0,iz)] - x[9*NS+S(ix,iy0,iz+1)] - x[13*NS+s];
            os2 << X(ix) << "," << Z(iz) << ","
                << std::hypot(x[0*NS+s], x[1*NS+s]) << ","
                << std::hypot(x[2*NS+s], x[3*NS+s]) << ","
                << std::hypot(x[4*NS+s], x[5*NS+s]) << ","
                << std::hypot(x[6*NS+s], x[7*NS+s]) << ","
                << (Fz8/(p.gs*a*a)) << "," << (-Fy8/(p.gs*a*a)) << "\n";
        }
    }
    return 0;
}
