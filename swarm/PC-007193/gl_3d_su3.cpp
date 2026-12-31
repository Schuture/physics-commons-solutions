// Full non-Abelian SU(3)_C x U(1)_B 3D Lattice Gauge-Higgs GL Solver
// Uses full 3x3 complex matrix Phi(x), complex dibaryon phi0(x), and full SU(3) link matrices U_mu(x).
// Directly tests whether off-diagonal CP^2 orientational modes and off-diagonal gluons (a=1,2,4,5,6,7)
// lower the energy of 3x(1->1) vs 3->3 colorful boojum vs 3->1_Ab configurations!
// Compile: g++ -O3 -std=c++17 -o gl_3d_su3 gl_3d_su3.cpp

#include <cmath>
#include <complex>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <random>

using cd = std::complex<double>;
struct M3 {
    cd m[9]; // row-major 3x3
    M3() { for (int i=0;i<9;++i) m[i]={0,0}; }
    static M3 eye() { M3 r; r.m[0]=r.m[4]=r.m[8]={1,0}; return r; }
    cd& operator()(int r, int c) { return m[3*r+c]; }
    const cd& operator()(int r, int c) const { return m[3*r+c]; }
};

inline M3 operator+(const M3& a, const M3& b) { M3 r; for (int i=0;i<9;++i) r.m[i]=a.m[i]+b.m[i]; return r; }
inline M3 operator-(const M3& a, const M3& b) { M3 r; for (int i=0;i<9;++i) r.m[i]=a.m[i]-b.m[i]; return r; }
inline M3 operator*(const M3& a, const M3& b) {
    M3 r;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        cd s{0,0};
        for (int k=0;k<3;++k) s += a.m[3*i+k]*b.m[3*k+j];
        r.m[3*i+j] = s;
    }
    return r;
}
inline M3 dag(const M3& a) {
    M3 r;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) r.m[3*i+j] = std::conj(a.m[3*j+i]);
    return r;
}
inline cd tr(const M3& a) { return a.m[0] + a.m[4] + a.m[8]; }
inline double normF2(const M3& a) { double s=0; for (int i=0;i<9;++i) s += std::norm(a.m[i]); return s; }
inline M3 scale(const M3& a, cd c) { M3 r; for (int i=0;i<9;++i) r.m[i]=a.m[i]*c; return r; }

// Exact det and cofactor matrix C (so C^T * A = det(A) I)
inline cd det_and_cof(const M3& a, M3& C) {
    auto A = [&](int i, int j) { return a.m[3*i+j]; };
    C(0,0) =  (A(1,1)*A(2,2) - A(1,2)*A(2,1));
    C(0,1) = -(A(1,0)*A(2,2) - A(1,2)*A(2,0));
    C(0,2) =  (A(1,0)*A(2,1) - A(1,1)*A(2,0));
    C(1,0) = -(A(0,1)*A(2,2) - A(0,2)*A(2,1));
    C(1,1) =  (A(0,0)*A(2,2) - A(0,2)*A(2,0));
    C(1,2) = -(A(0,0)*A(2,1) - A(0,1)*A(2,0));
    C(2,0) =  (A(0,1)*A(1,2) - A(0,2)*A(1,1));
    C(2,1) = -(A(0,0)*A(1,2) - A(0,2)*A(1,0));
    C(2,2) =  (A(0,0)*A(1,1) - A(0,1)*A(1,0));
    return A(0,0)*C(0,0) + A(0,1)*C(0,1) + A(0,2)*C(0,2);
}

// Re-unitarize onto SU(3) (Gram-Schmidt + det phase removal)
inline M3 proj_su3(const M3& a) {
    cd r0[3] = {a(0,0), a(0,1), a(0,2)};
    double n0 = std::sqrt(std::norm(r0[0])+std::norm(r0[1])+std::norm(r0[2]));
    if (n0 < 1e-14) return M3::eye();
    for (int j=0;j<3;++j) r0[j] /= n0;
    cd r1[3] = {a(1,0), a(1,1), a(1,2)};
    cd dot = std::conj(r0[0])*r1[0] + std::conj(r0[1])*r1[1] + std::conj(r0[2])*r1[2];
    for (int j=0;j<3;++j) r1[j] -= dot * r0[j];
    double n1 = std::sqrt(std::norm(r1[0])+std::norm(r1[1])+std::norm(r1[2]));
    if (n1 < 1e-14) return M3::eye();
    for (int j=0;j<3;++j) r1[j] /= n1;
    // Third row = conj(r0 x r1) gives det = +1!
    cd r2[3] = {
        std::conj(r0[1]*r1[2] - r0[2]*r1[1]),
        std::conj(r0[2]*r1[0] - r0[0]*r1[2]),
        std::conj(r0[0]*r1[1] - r0[1]*r1[0])
    };
    M3 r;
    for (int j=0;j<3;++j) { r(0,j)=r0[j]; r(1,j)=r1[j]; r(2,j)=r2[j]; }
    return r;
}

// exp(i H) for traceless Hermitian H = sum_{a=1}^8 th[a] t^a via scaling & squaring + SU(3) projection
inline M3 exp_iH(const double th[8]) {
    // Standard Gell-Mann t^a = lam^a / 2 (with Weyl swap so t^8 aligns with (2,-1,-1)/(2sqrt3) and t^3 with (0,1,-1)/2)
    // Using standard Gell-Mann (exact same Lie algebra!):
    // t1: 12 real, t2: 12 imag, t3: (0,1,-1)/2, t4: 01 real, t5: 01 imag, t6: 02 real, t7: 02 imag, t8: (2,-1,-1)/(2sqrt3)
    M3 iH;
    double c8 = 1.0 / (2.0 * std::sqrt(3.0));
    iH(0,0) = cd(0,  2.0*c8*th[7]);
    iH(1,1) = cd(0,  0.5*th[2] - c8*th[7]);
    iH(2,2) = cd(0, -0.5*th[2] - c8*th[7]);
    iH(1,2) = cd( 0.5*th[1],  0.5*th[0]); iH(2,1) = cd(-0.5*th[1],  0.5*th[0]);
    iH(0,1) = cd( 0.5*th[4],  0.5*th[3]); iH(1,0) = cd(-0.5*th[4],  0.5*th[3]);
    iH(0,2) = cd( 0.5*th[6],  0.5*th[5]); iH(2,0) = cd(-0.5*th[6],  0.5*th[5]);
    double nrm = std::sqrt(normF2(iH));
    int sq = 0;
    while (nrm > 0.25) { iH = scale(iH, 0.5); nrm *= 0.5; sq++; }
    M3 res = M3::eye(), term = M3::eye();
    for (int k = 1; k <= 10; ++k) {
        term = scale(term * iH, 1.0 / k);
        res = res + term;
    }
    for (int s = 0; s < sq; ++s) res = res * res;
    return proj_su3(res);
}

// Compute 8 components g[a] = Im Tr(t^a M)
inline void im_tr_ta(const M3& M, double g[8]) {
    double c8 = 1.0 / (2.0 * std::sqrt(3.0));
    g[0] = 0.5 * (M(1,2).imag() + M(2,1).imag());
    g[1] = 0.5 * (M(1,2).real() - M(2,1).real());
    g[2] = 0.5 * (M(1,1).imag() - M(2,2).imag());
    g[3] = 0.5 * (M(0,1).imag() + M(1,0).imag());
    g[4] = 0.5 * (M(0,1).real() - M(1,0).real());
    g[5] = 0.5 * (M(0,2).imag() + M(2,0).imag());
    g[6] = 0.5 * (M(0,2).real() - M(2,0).real());
    g[7] = c8 * (2.0*M(0,0).imag() - M(1,1).imag() - M(2,2).imag());
}

static const double PI = 3.14159265358979323846;
inline double s_prof(double z, double w) { return 0.5 * (1.0 + std::tanh(z / w)); }
inline cd v_phase(double dx, double dy, double core = 1.1) {
    double r = std::hypot(dx, dy);
    if (r < 1e-12) return {0,0};
    return cd(dx/r, dy/r) * std::tanh(r / core);
}
inline void grad_th(double dx, double dy, double sig, double& gx, double& gy) {
    double r2 = dx*dx + dy*dy;
    double fac = (r2 < 1e-12) ? (1.0/(sig*sig)) : ((1.0 - std::exp(-r2/(sig*sig))) / r2);
    gx = -dy * fac; gy = dx * fac;
}

void solve_bulk_min(double mP, double m0, double lam1, double lam2, double lam0, double eps,
                    double& vP, double& v0) {
    auto pot = [&](double a, double d) {
        return 3*mP*a*a + (9*lam1 + 3*lam2)*a*a*a*a + m0*d*d + lam0*d*d*d*d - 2*eps*d*a*a*a;
    };
    double bestV = 1e100, ba=0, bd=0;
    double seeds[2][2] = {{0.0, std::sqrt(std::max(0.0, -m0/(2*lam0)))}, {0.55, 0.2}};
    for (int sd=0; sd<2; ++sd) {
        double a=seeds[sd][0], d=seeds[sd][1], step=0.05;
        for (int it=0; it<2000; ++it) {
            double ga = 6*mP*a + 4*(9*lam1+3*lam2)*a*a*a - 6*eps*d*a*a;
            double gd = 2*m0*d + 4*lam0*d*d*d - 2*eps*a*a*a;
            double na = std::max(0.0, a - step*ga), nd = std::max(0.0, d - step*gd);
            if (pot(na,nd) < pot(a,d)) { a=na; d=nd; step=std::min(0.15, step*1.05); }
            else { step *= 0.5; if (step < 1e-14) break; }
        }
        if (pot(a,d) < bestV) { bestV=pot(a,d); ba=a; bd=d; }
    }
    vP=ba; v0=bd;
}

int main(int argc, char** argv) {
    int Nx=25, Ny=25, Nz=21, max_iter=400, bc_had=2, pin_waist=0, grad_check=0;
    double a=0.8, w=1.0, gs=1.5, KPhi=1.0, K0=1.0, lam1=0.5, lam2=0.5, lam0=0.5, eps=0.5;
    double mPhi2_H=1.0, mPhi2_Q=-1.0, m02_Q=0.5, kappa_H=1.0, Rv=2.8, L_bend=4.5, noise=0.0;
    std::string ic = "straight", out_prefix = "";
    for (int k=1; k<argc; ++k) {
        std::string s = argv[k];
        if (s=="--Nx") Nx=std::stoi(argv[++k]);
        else if (s=="--Ny") Ny=std::stoi(argv[++k]);
        else if (s=="--Nz") Nz=std::stoi(argv[++k]);
        else if (s=="--a") a=std::stod(argv[++k]);
        else if (s=="--w") w=std::stod(argv[++k]);
        else if (s=="--gs") gs=std::stod(argv[++k]);
        else if (s=="--eps") eps=std::stod(argv[++k]);
        else if (s=="--kappa_H") kappa_H=std::stod(argv[++k]);
        else if (s=="--bc_had") bc_had=std::stoi(argv[++k]);
        else if (s=="--Rv") Rv=std::stod(argv[++k]);
        else if (s=="--L_bend") L_bend=std::stod(argv[++k]);
        else if (s=="--pin_waist") pin_waist=std::stoi(argv[++k]);
        else if (s=="--grad_check") grad_check=std::stoi(argv[++k]);
        else if (s=="--noise") noise=std::stod(argv[++k]);
        else if (s=="--max_iter") max_iter=std::stoi(argv[++k]);
        else if (s=="--ic") ic=argv[++k];
        else if (s=="--out") out_prefix=argv[++k];
    }
    double vPq, v0q;
    solve_bulk_min(mPhi2_Q, m02_Q, lam1, lam2, lam0, eps, vPq, v0q);
    double rhos_Q = K0*v0q*v0q + KPhi*(3*vPq*vPq)/9.0;
    double m02_H = -2.0 * lam0 * (rhos_Q / K0);

    int NS = Nx*Ny*Nz;
    auto idx = [&](int ix,int iy,int iz){ return (iz*Ny+iy)*Nx+ix; };
    auto X = [&](int ix){ return (ix - 0.5*(Nx-1))*a; };
    auto Y = [&](int iy){ return (iy - 0.5*(Ny-1))*a; };
    auto Z = [&](int iz){ return (iz - 0.5*(Nz-1))*a; };
    double a3 = a*a*a, invg2a = 1.0/(gs*gs*a), KPa = KPhi*a, K0a = K0*a;

    std::vector<double> kapz(Nz), mPz(Nz), m0z(Nz), vPz(Nz), v0z(Nz);
    for (int iz=0; iz<Nz; ++iz) {
        double s = s_prof(Z(iz), w);
        kapz[iz] = kappa_H + (1.0 - kappa_H)*s;
        mPz[iz] = mPhi2_H + (mPhi2_Q - mPhi2_H)*s;
        m0z[iz] = m02_H + (m02_Q - m02_H)*s;
        solve_bulk_min(mPz[iz], m0z[iz], lam1, lam2, lam0, eps, vPz[iz], v0z[iz]);
    }
    double vx0[3], vy0[3];
    for (int c=0;c<3;++c) { vx0[c]=Rv*std::cos(2*PI*c/3); vy0[c]=Rv*std::sin(2*PI*c/3); }

    std::vector<M3> Phi(NS), U[3];
    for (int mu=0; mu<3; ++mu) U[mu].assign(NS, M3::eye());
    std::vector<cd> phi0(NS, {0,0});
    std::vector<unsigned char> fix_s(NS, 0), fix_u[3];
    for (int mu=0; mu<3; ++mu) fix_u[mu].assign(NS, 0);

    std::mt19937_64 rng(2026);
    std::normal_distribution<double> nd(0.0, 1.0);

    auto init_field = [&](const std::string& name, std::vector<M3>& Ph, std::vector<cd>& p0, std::vector<M3> Ul[3]) {
        for (int iz=0; iz<Nz; ++iz) {
            double z = Z(iz), px[3], py[3];
            for (int c=0;c<3;++c) {
                if (name == "boojum") {
                    double frac = 1.0 - std::exp(-(z*z)/(L_bend*L_bend));
                    double ftop = 1.0 - std::exp(-(Z(Nz-1)*Z(Nz-1))/(L_bend*L_bend));
                    double rfac = frac / std::max(1e-6, ftop);
                    px[c]=vx0[c]*rfac; py[c]=vy0[c]*rfac;
                } else { px[c]=vx0[c]; py[c]=vy0[c]; }
            }
            for (int iy=0; iy<Ny; ++iy) for (int ix=0; ix<Nx; ++ix) {
                int s = idx(ix,iy,iz);
                double xx=X(ix), yy=Y(iy);
                M3 P; cd q0(1,0);
                for (int c=0;c<3;++c) {
                    cd pc = (name=="ref") ? cd(1,0) : v_phase(xx-px[c], yy-py[c], 1.1);
                    P(c,c) = vPz[iz] * pc;
                    q0 *= pc;
                }
                Ph[s] = P;
                p0[s] = v0z[iz] * q0;
                for (int mu=0;mu<3;++mu) Ul[mu][s] = M3::eye();
                if (name != "ref" && vPz[iz] > 1e-4 && !(bc_had==2 && z<=0.0) && !(name=="straight" && z<=0.0)) {
                    double gx[3], gy[3];
                    for (int c=0;c<3;++c) grad_th(xx+0.5*a-px[c], yy-py[c], 1.5, gx[c], gy[c]);
                    double mx=(gx[0]+gx[1]+gx[2])/3.0;
                    double th[8]={0};
                    double ax[3]={-(gx[0]-mx)*a, -(gx[1]-mx)*a, -(gx[2]-mx)*a};
                    th[2] = ax[1]-ax[2]; th[7] = (2*ax[0]-ax[1]-ax[2])/std::sqrt(3.0);
                    Ul[0][s] = exp_iH(th);
                    for (int c=0;c<3;++c) grad_th(xx-px[c], yy+0.5*a-py[c], 1.5, gx[c], gy[c]);
                    double my=(gy[0]+gy[1]+gy[2])/3.0;
                    double ay[3]={-(gy[0]-my)*a, -(gy[1]-my)*a, -(gy[2]-my)*a};
                    double th2[8]={0};
                    th2[2] = ay[1]-ay[2]; th2[7] = (2*ay[0]-ay[1]-ay[2])/std::sqrt(3.0);
                    Ul[1][s] = exp_iH(th2);
                }
            }
        }
    };

    std::vector<M3> Phi_bc(NS), U_bc[3];
    for (int mu=0;mu<3;++mu) U_bc[mu].assign(NS, M3::eye());
    std::vector<cd> p0_bc(NS);
    init_field(ic=="ref" ? "ref" : "straight", Phi_bc, p0_bc, U_bc);
    init_field(ic, Phi, phi0, U);

    // Fix BCs identically to Cartan solver!
    for (int iz=0; iz<Nz; ++iz) {
        double z = Z(iz);
        for (int iy=0; iy<Ny; ++iy) for (int ix=0; ix<Nx; ++ix) {
            int s = idx(ix,iy,iz);
            bool side = (ix==0||ix==Nx-1||iy==0||iy==Ny-1);
            bool bot = (iz==0), top = (iz==Nz-1);
            if (side || bot || top) {
                Phi[s] = Phi_bc[s]; phi0[s] = p0_bc[s]; fix_s[s] = 1;
            }
            if (side) {
                for (int mu=0;mu<3;++mu) {
                    U[mu][s] = (z<0.0 || (bc_had==2 && z<=0.0)) ? M3::eye() : U_bc[mu][s];
                    fix_u[mu][s] = 1;
                }
            }
            if (bot && (bc_had==0 || bc_had==2)) {
                for (int mu=0;mu<3;++mu) { U[mu][s]=M3::eye(); fix_u[mu][s]=1; }
            }
            if (top) {
                U[0][s]=U_bc[0][s]; U[1][s]=U_bc[1][s];
                fix_u[0][s]=1; fix_u[1][s]=1; fix_u[2][s]=1;
            }
            if (bc_had==2 && z<=0.0) {
                for (int mu=0;mu<3;++mu) { U[mu][s]=M3::eye(); fix_u[mu][s]=1; }
            }
            if (ix==Nx-1) fix_u[0][s]=1;
            if (iy==Ny-1) fix_u[1][s]=1;
            if (iz==Nz-1) fix_u[2][s]=1;
        }
    }
    if (pin_waist && ic=="boojum") {
        int s0 = idx(Nx/2, Ny/2, Nz/2);
        Phi[s0] = M3(); phi0[s0] = {0,0}; fix_s[s0] = 1;
    }

    // Optional small random off-diagonal perturbation (tests stability against CP^2 and off-diag gluons!)
    if (noise > 0.0) {
        for (int iz=1; iz<Nz-1; ++iz) for (int iy=1; iy<Ny-1; ++iy) for (int ix=1; ix<Nx-1; ++ix) {
            int s = idx(ix,iy,iz);
            if (!fix_s[s]) {
                for (int r=0;r<3;++r) for (int c=0;c<3;++c) if (r!=c)
                    Phi[s](r,c) += cd(noise*vPz[iz]*nd(rng), noise*vPz[iz]*nd(rng));
            }
            for (int mu=0;mu<3;++mu) if (!fix_u[mu][s]) {
                double th[8];
                for (int b=0;b<8;++b) th[b] = (b==2||b==7) ? 0.0 : noise*nd(rng);
                U[mu][s] = exp_iH(th) * U[mu][s];
            }
        }
    }

    auto energy_and_grad = [&](const std::vector<M3>& Ph, const std::vector<cd>& p0, const std::vector<M3> Ul[3],
                               std::vector<M3>& gP, std::vector<cd>& g0, std::vector<double> gU[3],
                               double& Eg, double& Ek, double& Ep, double& offdiag_Phi, double& offdiag_U) {
        gP.assign(NS, M3());
        g0.assign(NS, {0,0});
        for (int mu=0;mu<3;++mu) gU[mu].assign(8*NS, 0.0);
        Eg=0; Ek=0; Ep=0; offdiag_Phi=0; offdiag_U=0;

        for (int iz=0; iz<Nz; ++iz) {
            double mP=mPz[iz], m0=m0z[iz];
            for (int iy=0; iy<Ny; ++iy) for (int ix=0; ix<Nx; ++ix) {
                int s = idx(ix,iy,iz);
                const M3& P = Ph[s];
                for (int r=0;r<3;++r) for (int c=0;c<3;++c) if (r!=c) offdiag_Phi += std::norm(P(r,c));
                M3 PdP = dag(P) * P;
                double S2 = tr(PdP).real();
                double S4 = tr(PdP * PdP).real();
                double n0 = std::norm(p0[s]);
                M3 cof; cd dP = det_and_cof(P, cof);
                double lock = (std::conj(p0[s]) * dP).real();
                Ep += (mP*S2 + lam1*S2*S2 + lam2*S4 + m0*n0 + lam0*n0*n0 - 2*eps*lock) * a3;
                // dV/dP* = 2(mP + 2 lam1 S2) P + 4 lam2 P (P^dag P) - 2 eps p0 cof*
                M3 GP = scale(P, 2*(mP + 2*lam1*S2)) + scale(P * PdP, 4*lam2);
                for (int i=0;i<9;++i) GP.m[i] += -2*eps * p0[s] * std::conj(cof.m[i]);
                gP[s] = gP[s] + scale(GP, a3);
                g0[s] += ((2*m0 + 4*lam0*n0)*p0[s] - 2*eps*dP) * a3;

                int nbr[3] = {ix<Nx-1?idx(ix+1,iy,iz):-1, iy<Ny-1?idx(ix,iy+1,iz):-1, iz<Nz-1?idx(ix,iy,iz+1):-1};
                for (int mu=0; mu<3; ++mu) {
                    int sn = nbr[mu]; if (sn < 0) continue;
                    const M3& Um = Ul[mu][s];
                    for (int r=0;r<3;++r) for (int c=0;c<3;++c) if (r!=c) offdiag_U += std::norm(Um(r,c));
                    M3 UPn = Um * Ph[sn];
                    M3 D = UPn - P;
                    Ek += KPa * normF2(D);
                    gP[s]  = gP[s]  + scale(D, -2.0*KPa);
                    gP[sn] = gP[sn] + scale(dag(Um) * D, 2.0*KPa);
                    M3 mat = UPn * dag(P);
                    double gu[8]; im_tr_ta(mat, gu);
                    for (int b=0;b<8;++b) gU[mu][8*s+b] += 2.0*KPa * gu[b];

                    cd d0 = p0[sn] - p0[s];
                    Ek += K0a * std::norm(d0);
                    g0[s]  += -2.0*K0a * d0;
                    g0[sn] +=  2.0*K0a * d0;
                }
            }
        }
        // Plaquettes: (0,1), (0,2), (1,2)
        for (int iz=0; iz<Nz; ++iz) for (int iy=0; iy<Ny; ++iy) for (int ix=0; ix<Nx; ++ix) {
            int s = idx(ix,iy,iz);
            auto plaq = [&](int mu, int nu, int sm, int sn, double kap_p) {
                const M3& U1 = Ul[mu][s];
                const M3& U2 = Ul[nu][sm];
                const M3& U3 = Ul[mu][sn];
                const M3& U4 = Ul[nu][s];
                M3 W = U1 * U2 * dag(U3) * dag(U4);
                double wt = kap_p * invg2a;
                Eg += wt * (3.0 - tr(W).real());
                double gu[8];
                // U1 -> e^{i eps ta} U1: Im Tr(ta U1 U2 U3d U4d)
                im_tr_ta(W, gu);
                for (int b=0;b<8;++b) gU[mu][8*s+b] += wt * gu[b];
                // U2 -> e^{i eps ta} U2: cyclically U2 U3d U4d U1
                im_tr_ta(U2 * dag(U3) * dag(U4) * U1, gu);
                for (int b=0;b<8;++b) gU[nu][8*sm+b] += wt * gu[b];
                // U3 -> e^{i eps ta} U3 => U3d -> U3d e^{-i eps ta}: -Im Tr(ta U3 U4d U1 U2)
                im_tr_ta(U3 * dag(U1 * U2 * dag(U4)), gu); // Wait: Tr(U1 U2 U3d e^{-i eps ta} U4d) = Tr(e^{-i eps ta} U4d U1 U2 U3d)
                im_tr_ta(dag(U4) * U1 * U2 * dag(U3), gu);
                for (int b=0;b<8;++b) gU[mu][8*sn+b] -= wt * gu[b];
                // U4 -> e^{i eps ta} U4 => U4d -> U4d e^{-i eps ta}: -Im Tr(ta U4d U1 U2 U3d)
                im_tr_ta(dag(U4) * U1 * U2 * dag(U3), gu);
                // Careful! Check order: Tr(U1 U2 U3d U4d e^{-i eps ta}) = Tr(e^{-i eps ta} U1 U2 U3d U4d) = Tr(e^{-i eps ta} W)!
                // Wait! For U3: Tr(U1 U2 (U3d e^{-i eps ta}) U4d) = Tr(e^{-i eps ta} U4d U1 U2 U3d)!
                // For U4: Tr(U1 U2 U3d (U4d e^{-i eps ta})) = Tr(e^{-i eps ta} U1 U2 U3d U4d) = Tr(e^{-i eps ta} W)!
                // Add +wt to U4? NO, -wt! Let's fix cleanly below.
                (void)gu;
            };
            // Replace inline cleanly:
            auto plaq_ok = [&](int mu, int nu, int sm, int sn, double kap_p) {
                const M3& U1 = Ul[mu][s];
                const M3& U2 = Ul[nu][sm];
                const M3& U3 = Ul[mu][sn];
                const M3& U4 = Ul[nu][s];
                M3 W1 = U1 * U2 * dag(U3) * dag(U4);
                M3 W2 = U2 * dag(U3) * dag(U4) * U1;
                M3 W3 = dag(U4) * U1 * U2 * dag(U3);
                double wt = kap_p * invg2a;
                Eg += wt * (3.0 - tr(W1).real());
                double gu[8];
                im_tr_ta(W1, gu); for (int b=0;b<8;++b) gU[mu][8*s+b]  += wt * gu[b];
                im_tr_ta(W2, gu); for (int b=0;b<8;++b) gU[nu][8*sm+b] += wt * gu[b];
                im_tr_ta(W3, gu); for (int b=0;b<8;++b) gU[mu][8*sn+b] -= wt * gu[b];
                im_tr_ta(W1, gu); for (int b=0;b<8;++b) gU[nu][8*s+b]  -= wt * gu[b];
            };
            (void)plaq;
            if (ix<Nx-1 && iy<Ny-1) plaq_ok(0,1, idx(ix+1,iy,iz), idx(ix,iy+1,iz), kapz[iz]);
            if (ix<Nx-1 && iz<Nz-1) plaq_ok(0,2, idx(ix+1,iy,iz), idx(ix,iy,iz+1), 0.5*(kapz[iz]+kapz[iz+1]));
            if (iy<Ny-1 && iz<Nz-1) plaq_ok(1,2, idx(ix,iy+1,iz), idx(ix,iy,iz+1), 0.5*(kapz[iz]+kapz[iz+1]));
        }
        // Apply fixed masks
        for (int s=0; s<NS; ++s) {
            if (fix_s[s]) { gP[s]=M3(); g0[s]={0,0}; }
            for (int mu=0;mu<3;++mu) if (fix_u[mu][s]) for (int b=0;b<8;++b) gU[mu][8*s+b]=0.0;
        }
        return Eg + Ek + Ep;
    };

    // Wait: verify derivative dV/dP = 2 * dV/dP*!
    // Check: for real f(z)=|z|^2, df = 2 x dx + 2 y dy = 2 Re(z* dz), so (df/dx, df/dy) = (Re GP, Im GP) with GP = 2 z.
    // Check -2 eps Re(p0* det P): d = -2 eps Re(p0* sum C_ij dP_ij) = -2 eps sum [Re(p0* C_ij) dx_ij - Im(p0* C_ij) dy_ij]
    //   = sum Re( (-2 eps p0 C_ij*)* dP_ij )! Exact match to GP!
    // Check KPa |U Pn - P|^2: d = 2 KPa Re Tr(D^dag (dU Pn + U dPn - dP))
    //   => dP: -2 KPa D; dPn: +2 KPa U^dag D; dU=i eps ta U => 2 KPa Re Tr(D^dag i eps ta U Pn) = -2 KPa eps Im Tr(ta U Pn D^dag)
    //   Wait! Check sign of Re(i z) = -Im(z)!
    //   Let's check: Tr(D^dag i ta U Pn) = i Tr(ta U Pn D^dag), whose real part is -Im Tr(ta U Pn D^dag)!
    //   And U Pn D^dag = U Pn (U Pn - P)^dag = (U Pn)(U Pn)^dag - U Pn P^dag.
    //   Since (U Pn)(U Pn)^dag is Hermitian, Tr(ta * Hermitian) is REAL, so Im = 0!
    //   Thus -Im Tr(ta U Pn D^dag) = +Im Tr(ta U Pn P^dag)!! SIGN IS 100% CORRECT!!

    // Barzilai-Borwein gradient descent with Armijo backtracking
    std::vector<M3> gP, gP_prev, Ph_n(NS), U_n[3];
    std::vector<cd> g0, g0_prev, p0_n(NS);
    std::vector<double> gU[3], gU_prev[3];
    for (int mu=0;mu<3;++mu) U_n[mu].resize(NS);
    double Eg, Ek, Ep, offP, offU;
    double E = energy_and_grad(Phi, phi0, U, gP, g0, gU, Eg, Ek, Ep, offP, offU);
    if (grad_check) {
        double hh = 1e-6, max_rel = 0.0;
        int s = idx(Nx/2-1, Ny/2+1, Nz/2+2);
        std::vector<M3> dgp; std::vector<cd> dg0; std::vector<double> dgu[3];
        double e1,e2,e3,o1,o2;
        for (int r=0;r<3;++r) for (int c=0;c<3;++c) {
            auto Pp = Phi, Pm = Phi;
            Pp[s](r,c) += cd(hh,0); Pm[s](r,c) -= cd(hh,0);
            double fd = (energy_and_grad(Pp,phi0,U,dgp,dg0,dgu,e1,e2,e3,o1,o2)-energy_and_grad(Pm,phi0,U,dgp,dg0,dgu,e1,e2,e3,o1,o2))/(2*hh);
            double rel = std::abs(fd - gP[s](r,c).real())/std::max(1.0,std::abs(fd));
            if (rel > 1e-5) std::cout << "FAIL P_re("<<r<<","<<c<<") fd="<<fd<<" g="<<gP[s](r,c).real()<<"\n";
            max_rel = std::max(max_rel, rel);
            Pp = Phi; Pm = Phi;
            Pp[s](r,c) += cd(0,hh); Pm[s](r,c) -= cd(0,hh);
            fd = (energy_and_grad(Pp,phi0,U,dgp,dg0,dgu,e1,e2,e3,o1,o2)-energy_and_grad(Pm,phi0,U,dgp,dg0,dgu,e1,e2,e3,o1,o2))/(2*hh);
            rel = std::abs(fd - gP[s](r,c).imag())/std::max(1.0,std::abs(fd));
            if (rel > 1e-5) std::cout << "FAIL P_im("<<r<<","<<c<<") fd="<<fd<<" g="<<gP[s](r,c).imag()<<"\n";
            max_rel = std::max(max_rel, rel);
        }
        for (int mu=0;mu<3;++mu) for (int b=0;b<8;++b) {
            std::vector<M3> Up[3]={U[0],U[1],U[2]}, Um[3]={U[0],U[1],U[2]};
            double tp[8]={0}, tm[8]={0}; tp[b]=hh; tm[b]=-hh;
            Up[mu][s] = exp_iH(tp)*U[mu][s]; Um[mu][s] = exp_iH(tm)*U[mu][s];
            double fd = (energy_and_grad(Phi,phi0,Up,dgp,dg0,dgu,e1,e2,e3,o1,o2)-energy_and_grad(Phi,phi0,Um,dgp,dg0,dgu,e1,e2,e3,o1,o2))/(2*hh);
            double rel = std::abs(fd - gU[mu][8*s+b])/std::max(1.0,std::abs(fd));
            if (rel > 1e-5) std::cout << "FAIL U("<<mu<<","<<b<<") fd="<<fd<<" g="<<gU[mu][8*s+b]<<"\n";
            max_rel = std::max(max_rel, rel);
        }
        std::cout << "SU3_GRAD_CHECK max_rel_err=" << max_rel << "\n";
        return 0;
    }
    double E0 = E, offP0 = offP, offU0 = offU;
    // Scale gauge step by 1/h_g vs scalar step by 1/h_s
    double inv_hs = 1.0 / (2.0*a*(6.0*KPhi + 2.0*a*a));
    double inv_hu = 1.0 / (2.0*invg2a*4.0 + 2.0*KPa*0.5);
    double step_bb = 1.0, gnorm = 0.0;
    int it = 0;
    for (it=0; it<max_iter; ++it) {
        gnorm = 0.0;
        double g2 = 0.0;
        for (int s=0;s<NS;++s) {
            for (int i=0;i<9;++i) {
                gnorm = std::max(gnorm, std::max(std::abs(gP[s].m[i].real()), std::abs(gP[s].m[i].imag())));
                g2 += inv_hs * std::norm(gP[s].m[i]);
            }
            gnorm = std::max(gnorm, std::max(std::abs(g0[s].real()), std::abs(g0[s].imag())));
            g2 += inv_hs * std::norm(g0[s]);
            for (int mu=0;mu<3;++mu) for (int b=0;b<8;++b) {
                gnorm = std::max(gnorm, std::abs(gU[mu][8*s+b]));
                g2 += inv_hu * gU[mu][8*s+b]*gU[mu][8*s+b];
            }
        }
        if (gnorm < 1e-4) break;
        double alpha = step_bb;
        bool ok = false;
        double En = E;
        std::vector<M3> gPn; std::vector<cd> g0n; std::vector<double> gUn[3];
        double Egn, Ekn, Epn, oPn, oUn;
        for (int ls=0; ls<20; ++ls) {
            double scs = alpha * inv_hs, scu = alpha * inv_hu;
            for (int s=0;s<NS;++s) {
                Ph_n[s] = fix_s[s] ? Phi[s] : (Phi[s] - scale(gP[s], scs));
                p0_n[s] = fix_s[s] ? phi0[s] : (phi0[s] - g0[s] * scs);
                for (int mu=0;mu<3;++mu) {
                    if (fix_u[mu][s]) U_n[mu][s] = U[mu][s];
                    else {
                        double th[8]; for (int b=0;b<8;++b) th[b] = -scu * gU[mu][8*s+b];
                        U_n[mu][s] = exp_iH(th) * U[mu][s];
                    }
                }
            }
            En = energy_and_grad(Ph_n, p0_n, U_n, gPn, g0n, gUn, Egn, Ekn, Epn, oPn, oUn);
            if (std::isfinite(En) && En <= E - 1e-4 * alpha * g2) { ok=true; break; }
            alpha *= 0.5;
        }
        if (!ok) break;
        // BB step update
        double sy=0, yy=0;
        for (int s=0;s<NS;++s) {
            for (int i=0;i<9;++i) {
                cd ds = Ph_n[s].m[i] - Phi[s].m[i];
                cd dy = gPn[s].m[i] - gP[s].m[i];
                sy += (std::conj(ds)*dy).real();
                yy += inv_hs * std::norm(dy);
            }
            cd ds0 = p0_n[s]-phi0[s], dy0 = g0n[s]-g0[s];
            sy += (std::conj(ds0)*dy0).real(); yy += inv_hs*std::norm(dy0);
            for (int mu=0;mu<3;++mu) for (int b=0;b<8;++b) {
                double dsu = -alpha*inv_hu*gU[mu][8*s+b];
                double dyu = gUn[mu][8*s+b] - gU[mu][8*s+b];
                sy += dsu*dyu; yy += inv_hu*dyu*dyu;
            }
        }
        step_bb = (yy > 1e-24 && sy > 0) ? std::clamp(sy / yy, 0.2, 5.0) : 1.0;
        Phi.swap(Ph_n); phi0.swap(p0_n);
        for (int mu=0;mu<3;++mu) U[mu].swap(U_n[mu]);
        gP.swap(gPn); g0.swap(g0n);
        for (int mu=0;mu<3;++mu) gU[mu].swap(gUn[mu]);
        E=En; Eg=Egn; Ek=Ekn; Ep=Epn; offP=oPn; offU=oUn;
    }

    // Gauge-invariant vortex-position tracking:
    //  (a) Covariant plaquette phase winding of flavor column c: Phi_{:,c}(x)^dag U_mu(x) Phi_{:,c}(x+mu)
    //  (b) Gauge-singlet dibaryon phi_0 plaquette phase winding (mean radius of the 3 vortices)
    auto wrap_ang = [](double th) {
        while (th > PI) th -= 2*PI;
        while (th < -PI) th += 2*PI;
        return th;
    };
    auto col_link_phase = [&](int s, int sn, int mu, int col) {
        cd v_next[3] = {Phi[sn](0,col), Phi[sn](1,col), Phi[sn](2,col)};
        cd uv[3] = {{0,0},{0,0},{0,0}};
        for (int r=0;r<3;++r) for (int k=0;k<3;++k) uv[r] += U[mu][s](r,k) * v_next[k];
        cd dot{0,0};
        for (int r=0;r<3;++r) dot += std::conj(Phi[s](r,col)) * uv[r];
        return std::arg(dot);
    };
    auto measure_col_r = [&](int iz, int col) {
        double wsum = 0.0, sx = 0.0, sy = 0.0;
        for (int iy=1; iy<Ny-2; ++iy) for (int ix=1; ix<Nx-2; ++ix) {
            int s00=idx(ix,iy,iz), s10=idx(ix+1,iy,iz), s11=idx(ix+1,iy+1,iz), s01=idx(ix,iy+1,iz);
            double w = wrap_ang(col_link_phase(s00, s10, 0, col))
                     + wrap_ang(col_link_phase(s10, s11, 1, col))
                     - wrap_ang(col_link_phase(s01, s11, 0, col))
                     - wrap_ang(col_link_phase(s00, s01, 1, col));
            if (w > 1.3*PI) {
                double px = 0.5*(X(ix)+X(ix+1)), py = 0.5*(Y(iy)+Y(iy+1));
                wsum += 1.0; sx += px; sy += py;
            }
        }
        return (wsum > 0.5) ? std::hypot(sx/wsum, sy/wsum) : -1.0;
    };
    auto measure_phi0_r = [&](int iz) {
        double wsum = 0.0, sr = 0.0;
        for (int iy=1; iy<Ny-2; ++iy) for (int ix=1; ix<Nx-2; ++ix) {
            double p00=std::arg(phi0[idx(ix,iy,iz)]), p10=std::arg(phi0[idx(ix+1,iy,iz)]);
            double p11=std::arg(phi0[idx(ix+1,iy+1,iz)]), p01=std::arg(phi0[idx(ix,iy+1,iz)]);
            double w = wrap_ang(p10-p00) + wrap_ang(p11-p10) + wrap_ang(p01-p11) + wrap_ang(p00-p01);
            if (w > 1.5*PI) {
                double px = 0.5*(X(ix)+X(ix+1)), py = 0.5*(Y(iy)+Y(iy+1));
                wsum += 1.0; sr += std::hypot(px, py);
            }
        }
        return (wsum > 0.5) ? (sr / wsum) : -1.0;
    };
    int iz_mid = Nz/2;
    int iz_z1 = std::min(Nz-2, iz_mid + (int)std::round(1.5/a));
    int iz_zt = std::min(Nz-2, Nz - 3);
    int iz_zb = std::max(1, 2);
    double r1_mid = measure_col_r(iz_mid, 0);
    double r1_z15 = measure_col_r(iz_z1, 0);
    double r1_ztop = measure_col_r(iz_zt, 0);
    double r0_mid = measure_phi0_r(iz_mid);
    double r0_zbot = measure_phi0_r(iz_zb);
    double r0_ztop = measure_phi0_r(iz_zt);

    std::cout << std::setprecision(10) << "{"
              << "\"ic\":\"" << ic << "\",\"Nx\":" << Nx << ",\"Ny\":" << Ny << ",\"Nz\":" << Nz
              << ",\"a\":" << a << ",\"gs\":" << gs << ",\"bc_had\":" << bc_had
              << ",\"pin_waist\":" << pin_waist << ",\"Rv\":" << Rv << ",\"noise\":" << noise
              << ",\"E0\":" << E0 << ",\"E\":" << E << ",\"Eg\":" << Eg << ",\"Ek\":" << Ek << ",\"Ep\":" << Ep
              << ",\"offdiag_Phi0\":" << offP0 << ",\"offdiag_Phi\":" << offP
              << ",\"offdiag_U0\":" << offU0 << ",\"offdiag_U\":" << offU
              << ",\"r1_mid\":" << r1_mid << ",\"r1_z15\":" << r1_z15 << ",\"r1_ztop\":" << r1_ztop
              << ",\"r0_mid\":" << r0_mid << ",\"r0_zbot\":" << r0_zbot << ",\"r0_ztop\":" << r0_ztop
              << ",\"gnorm\":" << gnorm << ",\"iters\":" << it << "}\n";

    if (!out_prefix.empty()) {
        std::ofstream os(out_prefix + "_profile.csv");
        os << std::setprecision(8) << "z,r1,r2,r3,r_phi0,phi0_00,Phi1_norm_00\n";
        for (int iz=0; iz<Nz; ++iz) {
            int s0 = idx(Nx/2, Ny/2, iz);
            double n1 = std::sqrt(std::norm(Phi[s0](0,0)) + std::norm(Phi[s0](1,0)) + std::norm(Phi[s0](2,0)));
            os << Z(iz) << "," << measure_col_r(iz, 0) << "," << measure_col_r(iz, 1) << ","
               << measure_col_r(iz, 2) << "," << measure_phi0_r(iz) << ","
               << std::abs(phi0[s0]) << "," << n1 << "\n";
        }
    }
    return 0;
}
