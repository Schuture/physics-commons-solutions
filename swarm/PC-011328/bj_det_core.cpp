// Fast, exact C++17 core for the 3D SU(2)-Higgs sphaleron fluctuation
// determinant using coupled-channel partial-wave Gelfand-Yaglom + exact
// variational derivative F_{sigma K}(nu) = d/d(nu^2) ln det[(-Delta + nu^2)/(-Delta_0 + nu^2)].
//
// Compile: g++ -O3 -shared -fPIC -std=c++17 bj_det_core.cpp -o libbj_det.so
//
// Single-threaded by design (respects shared-core budget).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace {

constexpr double PI = 3.1415926535897932384626433832795;
constexpr double INV_SQRT_2 = 0.70710678118654752440;
constexpr int MAXN = 7;

// Linear + cubic Hermite interpolation of background (f, fp, H, Hp) on uniform or arbitrary grid.
struct BgGrid {
    int n;
    double r_max;
    const double* r;
    const double* f;
    const double* fp;
    const double* H;
    const double* Hp;
    // Also scalar potential shift arrays (dVG, dVH) precomputed on grid!
    const double* dVG;
    const double* dVH;
    double m_H_sq;

    inline void eval(double rr, double& fv, double& fpv, double& Hv, double& Hpv, double& dvg, double& dvh) const {
        if (rr >= r_max) {
            fv = 1.0; fpv = 0.0; Hv = 1.0; Hpv = 0.0; dvg = 0.0; dvh = 0.0;
            return;
        }
        // Binary search (or cached hint could be added; n ~ 300-1500 so 10 steps)
        int lo = 0, hi = n - 1;
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (r[mid] <= rr) lo = mid;
            else hi = mid;
        }
        double h = r[hi] - r[lo];
        double t = (rr - r[lo]) / h;
        double omt = 1.0 - t;
        // Cubic Hermite for f and H using exact derivatives fp, Hp!
        double h00 = (1.0 + 2.0 * t) * omt * omt;
        double h10 = t * omt * omt * h;
        double h01 = t * t * (3.0 - 2.0 * t);
        double h11 = -t * t * omt * h;
        fv = h00 * f[lo] + h10 * fp[lo] + h01 * f[hi] + h11 * fp[hi];
        Hv = h00 * H[lo] + h10 * Hp[lo] + h01 * H[hi] + h11 * Hp[hi];
        // Derivative of cubic Hermite for fp, Hp (or linear for speed/smoothness)
        double dh00 = 6.0 * t * (t - 1.0) / h;
        double dh10 = (1.0 - 4.0 * t + 3.0 * t * t);
        double dh01 = -dh00;
        double dh11 = t * (3.0 * t - 2.0);
        fpv = dh00 * f[lo] + dh10 * fp[lo] + dh01 * f[hi] + dh11 * fp[hi];
        Hpv = dh00 * H[lo] + dh10 * Hp[lo] + dh01 * H[hi] + dh11 * Hp[hi];
        // Linear interpolation for dVG, dVH (evaluated on dense grid from exact V'(H^2), V''(H^2))
        dvg = omt * dVG[lo] + t * dVG[hi];
        dvh = omt * dVH[lo] + t * dVH[hi];
    }
};

// Potential evaluator matching bj_potentials.py identically.
// sector: 0 = M, 1 = E, 2 = FP.
// Outputs N, m[N], l_free[N], and fills V[N*N] (row-major).
void channel_specs(int sector, int K, double m_H, int& N, double m[MAXN], int l[MAXN]) {
    if (K == 0) {
        if (sector == 0) { N = 3; m[0]=1; m[1]=1; m[2]=1; l[0]=2; l[1]=0; l[2]=1; }
        else if (sector == 1) { N = 2; m[0]=1; m[1]=m_H; l[0]=1; l[1]=0; }
        else { N = 1; m[0]=1; l[0]=1; }
    } else if (K == 1) {
        if (sector == 0) { N = 6; for(int i=0;i<6;++i) m[i]=1; l[0]=1; l[1]=1; l[2]=3; l[3]=1; l[4]=2; l[5]=0; }
        else if (sector == 1) { N = 5; for(int i=0;i<4;++i) m[i]=1; m[4]=m_H; l[0]=2; l[1]=0; l[2]=2; l[3]=1; l[4]=1; }
        else { N = 3; m[0]=1; m[1]=1; m[2]=1; l[0]=2; l[1]=0; l[2]=1; }
    } else {
        if (sector == 0) { N = 7; for(int i=0;i<7;++i) m[i]=1; l[0]=K+2; l[1]=K; l[2]=K; l[3]=K-2; l[4]=K; l[5]=K+1; l[6]=K-1; }
        else if (sector == 1) { N = 6; for(int i=0;i<5;++i) m[i]=1; m[5]=m_H; l[0]=K+1; l[1]=K-1; l[2]=K+1; l[3]=K-1; l[4]=K; l[5]=K; }
        else { N = 3; m[0]=1; m[1]=1; m[2]=1; l[0]=K+1; l[1]=K-1; l[2]=K; }
    }
}

void eval_potential(int sector, int K, double r, double f, double fp, double H, double Hp, double dVG, double dVH, int N, double V[MAXN * MAXN]) {
    std::fill(V, V + N * N, 0.0);
    double H2m1 = H * H - 1.0;
    double fm1 = f - 1.0;
    double fp1 = f + 1.0;
    double inv_r = 1.0 / r;
    double inv_r2 = inv_r * inv_r;
    auto set_sym = [&](int i, int j, double val) {
        V[i * N + j] = val;
        V[j * N + i] = val;
    };

    if (K == 0) {
        if (sector == 0) {
            V[0*N+0] = H2m1 - (8.0 * r * fp - fm1 * (7.0 * f + 15.0)) / (3.0 * r * r);
            V[1*N+1] = H2m1 + 8.0 * (r * fp + fm1 * f) / (3.0 * r * r);
            V[2*N+2] = dVG + H2m1 + fm1 * (f + 3.0) / (2.0 * r * r);
            set_sym(0, 1, -std::sqrt(2.0) * (2.0 * r * fp - fm1 * (f + 3.0)) / (3.0 * r * r));
            set_sym(0, 2, std::sqrt(2.0 / 3.0) * (fm1 * H - 2.0 * r * Hp) * inv_r);
            set_sym(1, 2, 2.0 * (fm1 * H + r * Hp) / (std::sqrt(3.0) * r));
        } else if (sector == 1) {
            V[0*N+0] = H2m1 + 3.0 * (f * f - 1.0) * inv_r2;
            V[1*N+1] = dVH + 0.5 * fm1 * fm1 * inv_r2;
            set_sym(0, 1, -std::sqrt(2.0) * fm1 * H * inv_r);
        } else {
            V[0] = H2m1 + 2.0 * (f * f - 1.0) * inv_r2;
        }
        return;
    }

    if (K == 1) {
        double r2 = r * r;
        if (sector == 0) {
            V[0*N+0] = H2m1 + 12.0 * fp / (5.0 * r) + fm1 * (65.0 * f + 61.0) / (30.0 * r2);
            V[1*N+1] = H2m1 + 4.0 * fm1 * fm1 / (3.0 * r2);
            V[2*N+2] = H2m1 - 12.0 * fp / (5.0 * r) + fm1 * (10.0 * f + 34.0) / (5.0 * r2);
            V[3*N+3] = H2m1 + fm1 * (5.0 * f + 1.0) / (2.0 * r2);
            V[4*N+4] = dVG + H2m1 + fm1 * (f + 5.0) / (2.0 * r2);
            V[5*N+5] = dVG + H2m1 + fm1 * fm1 / (2.0 * r2);
            set_sym(0, 1, 2.0 * fm1 * fm1 / (3.0 * std::sqrt(5.0) * r2));
            set_sym(0, 2, (fm1 * (5.0 * f + 7.0) - 6.0 * r * fp) / (5.0 * std::sqrt(6.0) * r2));
            set_sym(0, 3, -(fm1 * (3.0 * f - 1.0) + 4.0 * r * fp) / (2.0 * std::sqrt(15.0) * r2));
            set_sym(0, 4, -(3.0 * fm1 * H + 4.0 * r * Hp) / (std::sqrt(10.0) * r));
            set_sym(1, 2, -std::sqrt(2.0 / 15.0) * fm1 * fm1 * inv_r2);
            set_sym(1, 3, 4.0 * (fm1 - r * fp) / (std::sqrt(3.0) * r2));
            set_sym(1, 5, 2.0 * Hp);
            set_sym(2, 3, -(fm1 * (f + 3.0) - 2.0 * r * fp) / (std::sqrt(10.0) * r2));
            set_sym(2, 4, -std::sqrt(3.0 / 5.0) * (fm1 * H - 2.0 * r * Hp) * inv_r);
            set_sym(3, 4, fm1 * H / (std::sqrt(6.0) * r));
            set_sym(3, 5, -2.0 * fm1 * H / (std::sqrt(3.0) * r));
        } else if (sector == 1) {
            V[0*N+0] = H2m1 - 4.0 * fp / (3.0 * r) + fm1 * (9.0 * f + 13.0) / (6.0 * r2);
            V[1*N+1] = H2m1 + 4.0 * fp / (3.0 * r) + fm1 * (6.0 * f - 2.0) / (3.0 * r2);
            V[2*N+2] = H2m1 + fm1 * (5.0 * f + 9.0) / (2.0 * r2);
            V[3*N+3] = dVG + H2m1 + fm1 * fp1 / (2.0 * r2);
            V[4*N+4] = dVH + fm1 * fm1 / (2.0 * r2);
            set_sym(0, 1, -(2.0 * r * fp - fm1 * (3.0 * f + 1.0)) / (3.0 * std::sqrt(2.0) * r2));
            set_sym(0, 2, (4.0 * r * fp + fm1 * (f - 3.0)) / (2.0 * std::sqrt(3.0) * r2));
            set_sym(0, 3, -(4.0 * r * Hp - fm1 * H) / (std::sqrt(6.0) * r));
            set_sym(0, 4, -fm1 * H / (std::sqrt(3.0) * r));
            set_sym(1, 2, -(2.0 * r * fp - fm1 * (f + 3.0)) / (std::sqrt(6.0) * r2));
            set_sym(1, 3, (2.0 * r * Hp + fm1 * H) / (std::sqrt(3.0) * r));
            set_sym(1, 4, -std::sqrt(2.0 / 3.0) * fm1 * H * inv_r);
            set_sym(2, 3, -fm1 * H / (std::sqrt(2.0) * r));
            set_sym(2, 4, -fm1 * H * inv_r);
            set_sym(3, 4, std::sqrt(2.0) * fm1 * inv_r2);
        } else {
            V[0*N+0] = H2m1 + fm1 * (5.0 * f + 13.0) / (3.0 * r2);
            V[1*N+1] = H2m1 + 4.0 * fm1 * fm1 / (3.0 * r2);
            V[2*N+2] = H2m1 + fm1 * fp1 * inv_r2;
            set_sym(0, 1, -std::sqrt(2.0) * fm1 * fm1 / (3.0 * r2));
        }
        return;
    }

    double Kf = static_cast<double>(K);
    double r2 = r * r;
    double K2 = Kf * Kf;
    double Kp1 = Kf + 1.0, Km1 = Kf - 1.0, Kp2 = Kf + 2.0;
    double tKp1 = 2.0 * Kf + 1.0, tKp3 = 2.0 * Kf + 3.0, tKm1 = 2.0 * Kf - 1.0;
    double fK2m1 = 4.0 * K2 - 1.0;

    if (sector == 0) {
        V[0*N+0] = H2m1 - 4.0 * fp * Kp2 / (r * tKp3) + fm1 * (4.0 * K2 + 3.0 * (f + 5.0) * Kf + 7.0 * f + 15.0) / (r2 * tKp3);
        V[1*N+1] = H2m1 + 4.0 * fp * Km1 / (r * tKm1) - fm1 * (8.0 * K2 * K2 - 6.0 * (f - 1.0) * K2 * Kf + (5.0 * f - 7.0) * K2 - 4.0 * Kf - 3.0 * f + 1.0) / (r2 * Kf * fK2m1);
        V[2*N+2] = H2m1 + 4.0 * fp * Kp2 / (r * tKp3) + fm1 * (8.0 * K2 * K2 + 2.0 * (3.0 * f + 13.0) * K2 * Kf + 23.0 * (f + 1.0) * K2 + 4.0 * (7.0 * f + 1.0) * Kf + 8.0 * f) / (r2 * tKp3 * tKp1 * Kp1);
        V[3*N+3] = H2m1 - 4.0 * fp * Km1 / (r * tKm1) - fm1 * (4.0 * K2 - (3.0 * f + 7.0) * Kf + 4.0 * (f + 1.0)) / (r2 * tKm1);
        V[4*N+4] = H2m1 + fm1 * ((f + 1.0) * Kf * Kp1 + 3.0 * f - 1.0) / (r2 * Kf * Kp1);
        V[5*N+5] = dVG + H2m1 + fm1 * (2.0 * Kf + f + 3.0) / (2.0 * r2);
        V[6*N+6] = dVG + H2m1 - fm1 * (2.0 * Kf - f - 1.0) / (2.0 * r2);

        set_sym(0, 1, -std::sqrt(Kp1 * Kp2 * tKm1 / tKp3) * (fm1 * fm1 / (r2 * tKp1)));
        set_sym(0, 2, -std::sqrt(Kp2 / Kp1) * (2.0 * fp / (r * tKp3) - fm1 * (4.0 * (f + 1.0) * Kf + f + 3.0) / (r2 * tKp3 * tKp1)));
        set_sym(0, 4, -std::sqrt(Kp2 / (tKp1 * tKp3 * Kp1)) * (2.0 * fp * Kf * inv_r - fm1 * (2.0 * (f + 1.0) * Kf - f + 1.0) * inv_r2));
        set_sym(0, 5, -std::sqrt(Kp2 / tKp3) * (2.0 * r * Hp - fm1 * H) * inv_r);
        set_sym(1, 2, 2.0 * fm1 * fm1 / (std::sqrt(tKp3 * tKm1) * r2 * tKp1));
        set_sym(1, 3, std::sqrt(Km1 / Kf) * (2.0 * fp / (r * tKm1) - fm1 * (4.0 * (f + 1.0) * Kf + 3.0 * f + 1.0) / (r2 * fK2m1)));
        // NOTE: fixes printed typo in hep-ph/9308310 App. A Eq. V^M_{25}, where 2*fp*(K+1)/(r*K)
        // must be 2*fp*(K+1)/r (matching V^M_{15}, V^M_{35}, V^M_{45} and exact tr(V_fp^2)=32).
        set_sym(1, 4, (2.0 * fp * Kp1 * inv_r + fm1 * (2.0 * (f - 1.0) * K2 + (f - 3.0) * Kf - 3.0 * f + 1.0) / (r2 * Kf)) / std::sqrt(fK2m1));
        set_sym(1, 6, -(2.0 * r * Hp * Kf + fm1 * H * Km1) / (std::sqrt(Kf * tKm1) * r));
        set_sym(2, 3, -std::sqrt(Kf * Km1 * tKp3 / tKm1) * (fm1 * fm1 / (r2 * tKp1)));
        set_sym(2, 4, (2.0 * fp * Kf * inv_r + fm1 * (2.0 * (f - 1.0) * K2 + (3.0 * f - 1.0) * Kf - 2.0 * f + 2.0) / (r2 * Kp1)) / std::sqrt(tKp1 * tKp3));
        set_sym(2, 5, (2.0 * r * Hp * Kp1 + fm1 * H * Kp2) / (std::sqrt(Kp1 * tKp3) * r));
        // NOTE: fixes 2nd printed typo in hep-ph/9308310 App. A Eq. V^M_{45}, where
        // (f+1)*K + 3*f + 1 must be 2*(f+1)*K + 3*f + 1 (exact Vf2M={-1,1,2,2,3}, LM_shift, & a_2).
        set_sym(3, 4, -std::sqrt(Km1 / (Kf * fK2m1)) * (2.0 * fp * Kp1 * inv_r - fm1 * (2.0 * (f + 1.0) * Kf + 3.0 * f + 1.0) * inv_r2));
        set_sym(3, 6, std::sqrt(Km1 / tKm1) * (2.0 * r * Hp - fm1 * H) * inv_r);
        set_sym(4, 5, Kf * fm1 * H / (std::sqrt(Kp1 * tKp1) * r));
        set_sym(4, 6, -Kp1 * fm1 * H / (std::sqrt(Kf * tKp1) * r));
    } else if (sector == 1) {
        V[0*N+0] = H2m1 - 4.0 * fp / (r * tKp1) + fm1 * (2.0 * (f + 1.0) * K2 + (3.0 * f + 7.0) * Kf + 4.0 * f + 4.0) / (r2 * tKp1 * Kp1);
        V[1*N+1] = H2m1 + 4.0 * fp / (r * tKp1) + fm1 * (2.0 * (f + 1.0) * K2 + (f - 3.0) * Kf + 3.0 * f - 1.0) / (r2 * Kf * tKp1);
        V[2*N+2] = H2m1 + fm1 * (4.0 * K2 * Kf + (3.0 * f + 11.0) * K2 + 9.0 * (f + 1.0) * Kf + 3.0 * f + 3.0) / (r2 * tKp1 * Kp1);
        V[3*N+3] = H2m1 - fm1 * (4.0 * K2 * Kf - (3.0 * f - 1.0) * (K2 - Kf - 1.0)) / (r2 * Kf * tKp1);
        V[4*N+4] = dVG + H2m1 + 0.5 * (f * f - 1.0) * inv_r2;
        V[5*N+5] = dVH + 0.5 * fm1 * fm1 * inv_r2;

        set_sym(0, 1, -(2.0 * r * fp - fm1 * (3.0 * f + 1.0)) / (std::sqrt(Kf * Kp1) * r2 * tKp1));
        set_sym(0, 2, -(std::sqrt(Kf * Kp2) / tKp1) * (2.0 * fp * inv_r + fm1 * (2.0 * (f - 1.0) * Kf - f - 1.0) / (r2 * Kp1)));
        set_sym(0, 3, std::sqrt(Km1 / Kf) / (r2 * tKp1) * (2.0 * r * fp * Kp1 - fm1 * (2.0 * (f + 1.0) * Kf + (3.0 * f + 1.0))));
        set_sym(0, 4, -(2.0 * r * Hp * Kp1 - fm1 * H) / (std::sqrt(Kp1 * tKp1) * r));
        set_sym(0, 5, -std::sqrt(Kf / tKp1) * fm1 * H * inv_r);
        set_sym(1, 2, std::sqrt(Kp2 / Kp1) / (r2 * tKp1) * (2.0 * r * fp * Kf - fm1 * (2.0 * (f + 1.0) * Kf - f + 1.0)));
        set_sym(1, 3, -std::sqrt(K2 - 1.0) / (Kf * tKp1 * r2) * (2.0 * r * fp * Kf + fm1 * (2.0 * (f - 1.0) * Kf + 3.0 * f - 1.0)));
        set_sym(1, 4, (2.0 * r * Hp * Kf + fm1 * H) / (std::sqrt(Kf * tKp1) * r));
        set_sym(1, 5, -std::sqrt(Kp1 / tKp1) * fm1 * H * inv_r);
        set_sym(2, 3, -std::sqrt(Km1 * Kp2) * fm1 * fm1 / (tKp1 * r2));
        set_sym(2, 4, std::sqrt(Kf * Kp2 / (Kp1 * tKp1)) * fm1 * H * inv_r);
        set_sym(2, 5, std::sqrt(Kp2 / tKp1) * fm1 * H * inv_r);
        set_sym(3, 4, -std::sqrt((K2 - 1.0) / (Kf * tKp1)) * fm1 * H * inv_r);
        set_sym(3, 5, std::sqrt(Km1 / tKp1) * fm1 * H * inv_r);
        set_sym(4, 5, std::sqrt(Kf * Kp1) * fm1 * inv_r2);
    } else {
        V[0*N+0] = H2m1 + fm1 * (4.0 * K2 + (3.0 * f + 7.0) * Kf + 2.0 * f + 2.0) / (tKp1 * r2);
        V[1*N+1] = H2m1 - fm1 * (4.0 * K2 - (3.0 * f - 1.0) * Kf - f - 1.0) / (tKp1 * r2);
        V[2*N+2] = H2m1 + (f * f - 1.0) * inv_r2;
        set_sym(0, 1, -std::sqrt(Kf * Kp1) * fm1 * fm1 / (tKp1 * r2));
    }
}

// Jacobi symmetric eigendecomposition for small N <= 7.
void jacobi_eigh(int N, double A[MAXN * MAXN], double evals[MAXN], double V[MAXN * MAXN]) {
    double M[MAXN * MAXN];
    std::memcpy(M, A, sizeof(double) * N * N);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            V[i * N + j] = (i == j ? 1.0 : 0.0);

    for (int iter = 0; iter < 100; ++iter) {
        int p = 0, q = 1;
        double mx = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double a = std::abs(M[i * N + j]);
                if (a > mx) { mx = a; p = i; q = j; }
            }
        if (mx < 1e-14) break;
        double app = M[p * N + p], aqq = M[q * N + q], apq = M[p * N + q];
        double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(phi), s = std::sin(phi);
        for (int i = 0; i < N; ++i) {
            if (i != p && i != q) {
                double mip = M[i * N + p], miq = M[i * N + q];
                M[i * N + p] = M[p * N + i] = c * mip - s * miq;
                M[i * N + q] = M[q * N + i] = s * mip + c * miq;
            }
        }
        M[p * N + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        M[q * N + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        M[p * N + q] = M[q * N + p] = 0.0;
        for (int i = 0; i < N; ++i) {
            double vip = V[i * N + p], viq = V[i * N + q];
            V[i * N + p] = c * vip - s * viq;
            V[i * N + q] = s * vip + c * viq;
        }
    }
    for (int i = 0; i < N; ++i) evals[i] = M[i * N + i];
}

// Gauss-Jordan inverse + log|det| + sign for N x N matrix (small N <= 7).
bool mat_inv_logdet(int N, const double A_in[MAXN * MAXN], double A_inv[MAXN * MAXN], double& logabs, int& sgn) {
    double M[MAXN * MAXN];
    std::memcpy(M, A_in, sizeof(double) * N * N);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            A_inv[i * N + j] = (i == j ? 1.0 : 0.0);
    sgn = 1;
    logabs = 0.0;
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double mx = std::abs(M[col * N + col]);
        for (int r = col + 1; r < N; ++r) {
            double a = std::abs(M[r * N + col]);
            if (a > mx) { mx = a; piv = r; }
        }
        if (mx < 1e-300) return false;
        if (piv != col) {
            for (int c = 0; c < N; ++c) {
                std::swap(M[col * N + c], M[piv * N + c]);
                std::swap(A_inv[col * N + c], A_inv[piv * N + c]);
            }
            sgn = -sgn;
        }
        double diag = M[col * N + col];
        if (diag < 0.0) sgn = -sgn;
        logabs += std::log(std::abs(diag));
        double inv_d = 1.0 / diag;
        for (int c = 0; c < N; ++c) {
            M[col * N + c] *= inv_d;
            A_inv[col * N + c] *= inv_d;
        }
        for (int r = 0; r < N; ++r) {
            if (r == col) continue;
            double f = M[r * N + col];
            if (f == 0.0) continue;
            for (int c = 0; c < N; ++c) {
                M[r * N + c] -= f * M[col * N + c];
                A_inv[r * N + c] -= f * A_inv[col * N + c];
            }
        }
    }
    return true;
}

// Compute log(i_l(z)) and d/dz log(i_l(z)) = i_l'(z)/i_l(z) accurately for ALL l >= 0, z > 0.
// Uses downward continued fraction (Miller/Lentz) for I_{nu+1}/I_nu and series/asymptotic for log i_l.
double bessel_I_ratio(double nu, double z) {
    // Returns I_{nu+1}(z) / I_nu(z) via Lentz continued fraction:
    //   I_{nu+1}/I_nu = 1 / (2(nu+1)/z + 1 / (2(nu+2)/z + ...))
    double tiny = 1e-300;
    double b0 = 2.0 * (nu + 1.0) / z;
    double f = b0;
    double C = f, D = 0.0;
    for (int k = 1; k <= 2000; ++k) {
        double bk = 2.0 * (nu + 1.0 + k) / z;
        D = bk + D;
        if (std::abs(D) < tiny) D = tiny;
        C = bk + 1.0 / C;
        if (std::abs(C) < tiny) C = tiny;
        D = 1.0 / D;
        double delta = C * D;
        f *= delta;
        if (std::abs(delta - 1.0) < 1e-15) break;
    }
    return 1.0 / f;
}

// Returns d/dz ln(i_l(z)) = i_l'(z) / i_l(z) = l/z + I_{l+3/2}(z)/I_{l+1/2}(z)
double dlog_il(int l, double z) {
    if (z <= 1e-8) return l / z + z / (2.0 * l + 3.0);
    return l / z + bessel_I_ratio(l + 0.5, z);
}

// Returns ln(i_l(z)) accurately via backward/forward recurrence using scaled i_l!
// Better: use exact log(i_0(z)) = ln(sinh(z)/z), and step up using i_{l}/i_{l-1} = I_{l+1/2}/I_{l-1/2}!
// Since I_{nu+1}/I_nu is ALWAYS in (0, 1) and exact via Lentz CF, summing ln(I_{k+1/2}/I_{k-1/2})
// is 100% immune to overflow/underflow for ANY l up to 10000 and ANY z > 0!!
double log_il(int l, double z) {
    if (z < 1e-3 && l >= 1) {
        // Use small-z power series: i_l(z) = z^l/(2l+1)!! * (1 + z^2/(2(2l+3)) + z^4/(8(2l+3)(2l+5)) + ...)
        double ln_df = (l + 1) * std::log(2.0) + std::lgamma(l + 1.5) - 0.5 * std::log(PI);
        double z2 = z * z;
        double t1 = z2 / (2.0 * (2 * l + 3));
        double t2 = t1 * z2 / (4.0 * (2 * l + 5));
        double t3 = t2 * z2 / (6.0 * (2 * l + 7));
        return l * std::log(z) - ln_df + std::log(1.0 + t1 + t2 + t3);
    }
    double ln_i0;
    if (z > 30.0) {
        ln_i0 = z - std::log(2.0 * z) + std::log(1.0 - std::exp(-2.0 * z));
    } else if (z > 1e-4) {
        ln_i0 = std::log(std::sinh(z) / z);
    } else {
        ln_i0 = z * z / 6.0;
    }
    double res = ln_i0;
    for (int k = 1; k <= l; ++k) {
        res += std::log(bessel_I_ratio(k - 0.5, z));
    }
    return res;
}

// Compute d/dz ln(i_l(z)) for free subtraction of (ln i_l - l ln r) at r_start,
// i.e. d/ds ln(i_l(sqrt(m^2+s) r)) = (r / (2 sqrt(m^2+s))) * dlog_il(l, sqrt(m^2+s) r).

// Classical Gram-Schmidt QR on (2N x N) matrix [U; Up], right-multiplying both U, Up by R^{-1}.
// Also applies the SAME R^{-1} to variational matrices [V; Vp] if with_var is true!
// Keeps U, Up perfectly conditioned for ANY r_max and ANY K!
void renorm_qr(int N, double U[MAXN*MAXN], double Up[MAXN*MAXN], double V[MAXN*MAXN], double Vp[MAXN*MAXN], bool with_var, double& log_scale, int& sign_flip) {
    // Column-wise norm scaling first (keeps columns O(1) before QR)
    for (int j = 0; j < N; ++j) {
        double n2 = 0.0;
        for (int i = 0; i < N; ++i) {
            n2 += U[i*N+j]*U[i*N+j] + Up[i*N+j]*Up[i*N+j];
        }
        double nrm = std::sqrt(n2);
        if (nrm > 0.0 && std::isfinite(nrm)) {
            double inv = 1.0 / nrm;
            for (int i = 0; i < N; ++i) {
                U[i*N+j] *= inv;
                Up[i*N+j] *= inv;
                if (with_var) {
                    V[i*N+j] *= inv;
                    Vp[i*N+j] *= inv;
                }
            }
            log_scale += std::log(nrm);
        }
    }
    // Modified Gram-Schmidt on stacked [U; Up] to get upper-triangular R (positive diagonal)
    double Q[2*MAXN*MAXN];
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Q[i*N+j] = U[i*N+j];
            Q[(i+N)*N+j] = Up[i*N+j];
        }
    double R[MAXN*MAXN] = {};
    for (int j = 0; j < N; ++j) {
        for (int k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int i = 0; i < 2*N; ++i) dot += Q[i*N+k] * Q[i*N+j];
            R[k*N+j] = dot;
            for (int i = 0; i < 2*N; ++i) Q[i*N+j] -= dot * Q[i*N+k];
        }
        double n2 = 0.0;
        for (int i = 0; i < 2*N; ++i) n2 += Q[i*N+j] * Q[i*N+j];
        double rjj = std::sqrt(n2);
        if (rjj < 1e-15) return; // safety skip
        R[j*N+j] = rjj;
        double inv = 1.0 / rjj;
        for (int i = 0; i < 2*N; ++i) Q[i*N+j] *= inv;
    }
    double R_inv[MAXN*MAXN];
    double logabsR;
    int sgnR;
    if (!mat_inv_logdet(N, R, R_inv, logabsR, sgnR)) return;
    log_scale += logabsR;
    if (sgnR < 0) sign_flip = -sign_flip;

    // U_new = U * R_inv, Up_new = Up * R_inv (note [U_new; Up_new] = Q, already orthonormal!)
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            U[i*N+j] = Q[i*N+j];
            Up[i*N+j] = Q[(i+N)*N+j];
        }
    if (with_var) {
        double Vt[MAXN*MAXN], Vpt[MAXN*MAXN];
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                double s1 = 0.0, s2 = 0.0;
                for (int k = 0; k < N; ++k) {
                    s1 += V[i*N+k] * R_inv[k*N+j];
                    s2 += Vp[i*N+k] * R_inv[k*N+j];
                }
                Vt[i*N+j] = s1;
                Vpt[i*N+j] = s2;
            }
        std::memcpy(V, Vt, sizeof(double)*N*N);
        std::memcpy(Vp, Vpt, sizeof(double)*N*N);
    }
}

// Compute exact channel Gelfand-Yaglom ln|det/det0|, sign, and exact variational F(nu) = d/d(nu^2) ln(det/det0)!
// Method: classic 4th-order Runge-Kutta on a fine graded radial grid (or adaptive DOPRI5 — RK4 with step
// control near r=0 and core is rock-solid, zero allocations, ultra-fast!).
void solve_channel_internal(
    const BgGrid& bg,
    int sector,
    int K,
    double nu,
    double r_start,
    double r_max,
    int n_steps_core,
    int n_steps_tail,
    bool with_var,
    double& out_ln_det,
    int& out_sign,
    double& out_F_nu,
    int& out_flips
) {
    int N;
    double m[MAXN];
    int l_free[MAXN];
    channel_specs(sector, K, std::sqrt(bg.m_H_sq), N, m, l_free);
    double s = nu * nu;
    double k2[MAXN], kappa[MAXN], diag_l[MAXN];
    for (int i = 0; i < N; ++i) {
        k2[i] = m[i] * m[i] + s;
        kappa[i] = std::sqrt(k2[i]);
        diag_l[i] = static_cast<double>(l_free[i] * (l_free[i] + 1));
    }

    // Core eigenbasis at r -> 0 (f=-1, fp=0, H=0, Hp=0, dVG=dVG(0), dVH=dVH(0))
    double Va[MAXN*MAXN], Vb[MAXN*MAXN];
    eval_potential(sector, K, 1e-4, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, N, Va);
    eval_potential(sector, K, 1.0,  -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, N, Vb);
    double L0[MAXN*MAXN];
    double scale_c2 = 1.0 / (1e8 - 1.0);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            L0[i*N+j] = (Va[i*N+j] - Vb[i*N+j]) * scale_c2 + (i == j ? diag_l[i] : 0.0);

    double evals[MAXN], Urot[MAXN*MAXN];
    jacobi_eigh(N, L0, evals, Urot);
    int l_tilde[MAXN];
    double kappa_tilde[MAXN];
    for (int j = 0; j < N; ++j) {
        double lt = (-1.0 + std::sqrt(std::max(1.0 + 4.0 * evals[j], 0.0))) * 0.5;
        l_tilde[j] = static_cast<int>(std::llround(lt));
        // Since Urot commutes with mass matrix, compute rotated k2_jj
        double k2j = 0.0;
        for (int i = 0; i < N; ++i) k2j += Urot[i*N+j] * Urot[i*N+j] * k2[i];
        kappa_tilde[j] = std::sqrt(k2j);
    }

    // Effective start radius: keep r_start small enough that core potential is tiny vs l_tilde(l_tilde+1)/r^2
    // Wait: for K >= 10, start slightly larger so h/r stays well-resolved (and core shift is < 1e-8).
    double rs = r_start;
    if (K >= 6) {
        double rs_k = 0.08 / static_cast<double>(K + 1);
        if (rs_k > rs) rs = rs_k;
        // Actually cap rs at 0.02 so f(rs) ~ -1 + a2 rs^2 is accurate
        if (rs > 0.02) rs = 0.02;
    }
    // Scale radial step counts with K and nu to guarantee RK4 error < 1e-8 at high K and high nu!
    int eff_core = std::max(n_steps_core, static_cast<int>(25 * (K + 4)));
    int eff_tail = std::max(n_steps_tail, static_cast<int>(80 * (nu + 2) + 15 * K));
    if (eff_core > 4000) eff_core = 4000;
    if (eff_tail > 4000) eff_tail = 4000;
    // Also evaluate Frobenius O(r^2) correction to initial derivative at rs
    double f0, fp0, H0, Hp0, dvg0, dvh0;
    bg.eval(rs, f0, fp0, H0, Hp0, dvg0, dvh0);
    double V_full[MAXN*MAXN], V_c2[MAXN*MAXN];
    eval_potential(sector, K, rs, f0, fp0, H0, Hp0, dvg0, dvh0, N, V_full);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            V_c2[i*N+j] = (Va[i*N+j] - Vb[i*N+j]) * scale_c2 / (rs * rs);

    double Umat[MAXN*MAXN] = {}, Up[MAXN*MAXN] = {}, Vmat[MAXN*MAXN] = {}, Vp[MAXN*MAXN] = {};
    double V0_rot[MAXN*MAXN] = {};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double sum = 0.0;
            for (int a = 0; a < N; ++a)
                for (int b = 0; b < N; ++b)
                    sum += Urot[a*N+i] * (V_full[a*N+b] - V_c2[a*N+b]) * Urot[b*N+j];
            V0_rot[i*N+j] = sum;
        }

    double ln_init = 0.0;
    double d_ln_init = 0.0;
    double W0[MAXN*MAXN] = {}, Wp0[MAXN*MAXN] = {}, DW0[MAXN*MAXN] = {}, DWp0[MAXN*MAXN] = {};
    for (int j = 0; j < N; ++j) {
        int lj = l_tilde[j];
        double kj = kappa_tilde[j];
        double z = kj * rs;
        double dli = dlog_il(lj, z);
        W0[j*N+j] = 1.0;
        double corr_V = V0_rot[j*N+j] * rs / (2.0 * lj + 3.0);
        Wp0[j*N+j] = 1.0 / rs + kj * dli + corr_V;
        if (with_var) {
            double d2li = 1.0 + lj * (lj + 1.0) / (z * z) - (2.0 / z) * dli;
            double d_dlog_ds = (0.5 / kj) * (dli + z * (d2li - dli * dli));
            DWp0[j*N+j] = d_dlog_ds;
            d_ln_init += (0.5 * rs / kj) * dli - 0.5 * lj / (kj * kj);
        }
        ln_init += log_il(lj, z) + std::log(rs) - lj * std::log(kj);
    }
    // Transform back to asymptotic basis: U = Urot * W0, etc.
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double s1=0, s2=0, s3=0, s4=0;
            for (int k = 0; k < N; ++k) {
                s1 += Urot[i*N+k] * W0[k*N+j];
                s2 += Urot[i*N+k] * Wp0[k*N+j];
                if (with_var) {
                    s3 += Urot[i*N+k] * DW0[k*N+j];
                    s4 += Urot[i*N+k] * DWp0[k*N+j];
                }
            }
            Umat[i*N+j] = s1; Up[i*N+j] = s2;
            Vmat[i*N+j] = s3; Vp[i*N+j] = s4;
        }

    // Build radial mesh: geometric core [rs, r_mid] + linear tail [r_mid, r_max]
    double r_mid = std::min(3.5, r_max);
    int n_tot = eff_core + eff_tail;
    std::vector<double> rg(n_tot + 1);
    double ratio = std::pow(r_mid / rs, 1.0 / eff_core);
    rg[0] = rs;
    for (int i = 1; i <= eff_core; ++i) rg[i] = rs * std::pow(ratio, i);
    for (int i = 1; i <= eff_tail; ++i) rg[eff_core + i] = r_mid + (r_max - r_mid) * (double(i) / eff_tail);

    auto get_A = [&](double rr, double A[MAXN*MAXN]) {
        double fv, fpv, Hv, Hpv, dvg, dvh;
        bg.eval(rr, fv, fpv, Hv, Hpv, dvg, dvh);
        eval_potential(sector, K, rr, fv, fpv, Hv, Hpv, dvg, dvh, N, A);
        double inv_r2 = 1.0 / (rr * rr);
        for (int i = 0; i < N; ++i) A[i*N+i] += k2[i] + diag_l[i] * inv_r2;
    };

    double log_scale = ln_init;
    int sign_flip = 1;
    // Determinant sign of Urot
    {
        double tmp[MAXN*MAXN], la; int sgU;
        mat_inv_logdet(N, Urot, tmp, la, sgU);
        sign_flip *= sgU;
    }
    int prev_sgn = 1;
    {
        double tmp[MAXN*MAXN], la;
        mat_inv_logdet(N, Umat, tmp, la, prev_sgn);
        prev_sgn *= sign_flip;
    }
    out_flips = 0;

    // RK4 integration with periodic QR orthonormalization
    double A0[MAXN*MAXN], Am[MAXN*MAXN], A1[MAXN*MAXN];
    double k1u[MAXN*MAXN], k1up[MAXN*MAXN], k1v[MAXN*MAXN], k1vp[MAXN*MAXN];
    double k2u[MAXN*MAXN], k2up[MAXN*MAXN], k2v[MAXN*MAXN], k2vp[MAXN*MAXN];
    double k3u[MAXN*MAXN], k3up[MAXN*MAXN], k3v[MAXN*MAXN], k3vp[MAXN*MAXN];
    double k4u[MAXN*MAXN], k4up[MAXN*MAXN], k4v[MAXN*MAXN], k4vp[MAXN*MAXN];
    double tu[MAXN*MAXN], tup[MAXN*MAXN], tv[MAXN*MAXN], tvp[MAXN*MAXN];

    auto matmul = [&](const double A[MAXN*MAXN], const double B[MAXN*MAXN], double C[MAXN*MAXN]) {
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                double sum = 0.0;
                for (int k = 0; k < N; ++k) sum += A[i*N+k] * B[k*N+j];
                C[i*N+j] = sum;
            }
    };

    get_A(rg[0], A0);
    int n_nn = N * N;
    int qr_every = 8;
    for (int step = 0; step < n_tot; ++step) {
        double r0 = rg[step], r1 = rg[step + 1];
        double h = r1 - r0;
        double h2 = 0.5 * h, h6 = h / 6.0;
        get_A(r0 + h2, Am);
        get_A(r1, A1);

        // k1
        std::memcpy(k1u, Up, sizeof(double)*n_nn);
        matmul(A0, Umat, k1up);
        if (with_var) {
            std::memcpy(k1v, Vp, sizeof(double)*n_nn);
            matmul(A0, Vmat, k1vp);
            for (int i = 0; i < n_nn; ++i) k1vp[i] += Umat[i];
        }
        // k2
        for (int i = 0; i < n_nn; ++i) {
            tu[i] = Umat[i] + h2 * k1u[i];
            tup[i] = Up[i] + h2 * k1up[i];
            k2u[i] = tup[i];
            if (with_var) {
                tv[i] = Vmat[i] + h2 * k1v[i];
                tvp[i] = Vp[i] + h2 * k1vp[i];
                k2v[i] = tvp[i];
            }
        }
        matmul(Am, tu, k2up);
        if (with_var) {
            matmul(Am, tv, k2vp);
            for (int i = 0; i < n_nn; ++i) k2vp[i] += tu[i];
        }
        // k3
        for (int i = 0; i < n_nn; ++i) {
            tu[i] = Umat[i] + h2 * k2u[i];
            tup[i] = Up[i] + h2 * k2up[i];
            k3u[i] = tup[i];
            if (with_var) {
                tv[i] = Vmat[i] + h2 * k2v[i];
                tvp[i] = Vp[i] + h2 * k2vp[i];
                k3v[i] = tvp[i];
            }
        }
        matmul(Am, tu, k3up);
        if (with_var) {
            matmul(Am, tv, k3vp);
            for (int i = 0; i < n_nn; ++i) k3vp[i] += tu[i];
        }
        // k4
        for (int i = 0; i < n_nn; ++i) {
            tu[i] = Umat[i] + h * k3u[i];
            tup[i] = Up[i] + h * k3up[i];
            k4u[i] = tup[i];
            if (with_var) {
                tv[i] = Vmat[i] + h * k3v[i];
                tvp[i] = Vp[i] + h * k3vp[i];
                k4v[i] = tvp[i];
            }
        }
        matmul(A1, tu, k4up);
        if (with_var) {
            matmul(A1, tv, k4vp);
            for (int i = 0; i < n_nn; ++i) k4vp[i] += tu[i];
        }
        for (int i = 0; i < n_nn; ++i) {
            Umat[i] += h6 * (k1u[i] + 2.0*k2u[i] + 2.0*k3u[i] + k4u[i]);
            Up[i]   += h6 * (k1up[i] + 2.0*k2up[i] + 2.0*k3up[i] + k4up[i]);
            if (with_var) {
                Vmat[i] += h6 * (k1v[i] + 2.0*k2v[i] + 2.0*k3v[i] + k4v[i]);
                Vp[i]   += h6 * (k1vp[i] + 2.0*k2vp[i] + 2.0*k3vp[i] + k4vp[i]);
            }
        }
        std::memcpy(A0, A1, sizeof(double)*n_nn);

        if ((step + 1) % qr_every == 0 || step == n_tot - 1) {
            double tmp[MAXN*MAXN], la; int sg;
            if (mat_inv_logdet(N, Umat, tmp, la, sg)) {
                int cur_sgn = sg * sign_flip;
                if (cur_sgn != prev_sgn) ++out_flips;
                prev_sgn = cur_sgn;
            }
            if (step < n_tot - 1) {
                renorm_qr(N, Umat, Up, Vmat, Vp, with_var, log_scale, sign_flip);
            }
        }
    }

    double U_inv[MAXN*MAXN], logabsU;
    int sgnU;
    if (!mat_inv_logdet(N, Umat, U_inv, logabsU, sgnU)) {
        out_ln_det = -std::numeric_limits<double>::infinity();
        out_sign = 0;
        out_F_nu = 0.0;
        return;
    }

    double ln_u0 = 0.0;
    double d_ln_u0 = 0.0;
    for (int i = 0; i < N; ++i) {
        double zi = kappa[i] * r_max;
        ln_u0 += log_il(l_free[i], zi) + std::log(r_max) - l_free[i] * std::log(kappa[i]);
        if (with_var) d_ln_u0 += (0.5 * r_max / kappa[i]) * dlog_il(l_free[i], zi) - 0.5 * l_free[i] / (kappa[i] * kappa[i]);
    }

    out_ln_det = log_scale + logabsU - ln_u0;
    out_sign = sgnU * sign_flip;
    if (with_var) {
        // Tr(U^{-1} V) + d_ln_init - d_ln_u0
        double tr = 0.0;
        for (int i = 0; i < N; ++i)
            for (int k = 0; k < N; ++k)
                tr += U_inv[i*N+k] * Vmat[k*N+i];
        out_F_nu = tr + d_ln_init - d_ln_u0;
    } else {
        out_F_nu = 0.0;
    }
}

// Exact Riccati log-derivative solver for delta_y(r) = u'(r) u(r)^{-1} - diag(y_0(r))
// and its exact variational derivative w(r) = d/d(nu^2) delta_y(r).
// ZERO overflow, ZERO r^K stiffness, ZERO cancellation with d_ln_u0 at large K or large nu!
// Valid whenever det u(r) != 0 on (0, inf) (always true for K >= 1 at nu > 0, and E/FP at all K, nu >= 0;
// also M0 for nu > omega_-). Returns false if a pole (negative mode) is encountered.
bool solve_channel_riccati(
    const BgGrid& bg,
    int sector,
    int K,
    double nu,
    double r_start,
    double r_max,
    int n_steps_core,
    int n_steps_tail,
    bool with_var,
    double& out_ln_det,
    double& out_F_nu
) {
    int N;
    double m[MAXN];
    int l_free[MAXN];
    channel_specs(sector, K, std::sqrt(bg.m_H_sq), N, m, l_free);
    double s = nu * nu;
    double k2[MAXN], kappa[MAXN], diag_l[MAXN];
    for (int i = 0; i < N; ++i) {
        k2[i] = m[i] * m[i] + s;
        kappa[i] = std::sqrt(k2[i]);
        diag_l[i] = static_cast<double>(l_free[i] * (l_free[i] + 1));
    }

    // Core eigenbasis at r -> 0
    double Va[MAXN*MAXN], Vb[MAXN*MAXN];
    eval_potential(sector, K, 1e-4, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, N, Va);
    eval_potential(sector, K, 1.0,  -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, N, Vb);
    double L0[MAXN*MAXN];
    double scale_c2 = 1.0 / (1e8 - 1.0);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            L0[i*N+j] = (Va[i*N+j] - Vb[i*N+j]) * scale_c2 + (i == j ? diag_l[i] : 0.0);

    double evals[MAXN], Urot[MAXN*MAXN];
    jacobi_eigh(N, L0, evals, Urot);
    int l_tilde[MAXN];
    double kappa_tilde[MAXN];
    for (int j = 0; j < N; ++j) {
        double lt = (-1.0 + std::sqrt(std::max(1.0 + 4.0 * evals[j], 0.0))) * 0.5;
        l_tilde[j] = static_cast<int>(std::llround(lt));
        double k2j = 0.0;
        for (int i = 0; i < N; ++i) k2j += Urot[i*N+j] * Urot[i*N+j] * k2[i];
        kappa_tilde[j] = std::sqrt(k2j);
    }

    // Note: in Riccati, we integrate d(r * delta_y)/d(ln r) -> no 1/r singularity!
    // Define Z(r) = r * delta_y(r), W(r) = r * d/ds delta_y(r), x = ln(r).
    // Since y = u' u^{-1} satisfies y' = A - y^2 and y_0' = A_0 - y_0^2:
    //   delta_y' = V - y_0 delta_y - delta_y y_0 - delta_y^2
    // Multiply by r^2: with x = ln r, dZ/dx = Z + r^2 delta_y':
    //   dZ/dx = Z + r^2 V - (r y_0) Z - Z (r y_0) - Z^2
    // And for W = r * w (where w = d/ds delta_y):
    //   dW/dx = W - (r dy0/ds) Z - Z (r dy0/ds) - (r y_0 + Z) W - W (r y_0 + Z)
    // Integral: ln det(u/u0) = ln_init_diff + int dx Tr(Z(x)) + tail(r_max)
    //           F_nu         = d_ln_init_diff + int dx Tr(W(x)) + w_tail(r_max)
    double rs = r_start;
    double f0, fp0, H0, Hp0, dvg0, dvh0;
    bg.eval(rs, f0, fp0, H0, Hp0, dvg0, dvh0);
    double V_full[MAXN*MAXN], V_c2[MAXN*MAXN];
    eval_potential(sector, K, rs, f0, fp0, H0, Hp0, dvg0, dvh0, N, V_full);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            V_c2[i*N+j] = (Va[i*N+j] - Vb[i*N+j]) * scale_c2 / (rs * rs);

    double V0_rot[MAXN*MAXN] = {};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double sum = 0.0;
            for (int a = 0; a < N; ++a)
                for (int b = 0; b < N; ++b)
                    sum += Urot[a*N+i] * (V_full[a*N+b] - V_c2[a*N+b]) * Urot[b*N+j];
            V0_rot[i*N+j] = sum;
        }

    // Core initial values in Urot basis for r*y and r*dy/ds.
    // CRITICAL: when m_H != 1, Urot mixes P_3 (m=1) and H_1 (m=m_H) in the E sector at O(1/r^2),
    // so the true core regular solution is u_reg(r) = Urot * diag(r^{l_tilde+1}) * [I + O(r^2)],
    // strictly INDEPENDENT of s = nu^2! Thus d/ds ln det u_reg(r_s) = 0 and d/ds ln det u_free(r_s) = 0,
    // and we MUST NOT inject a fake kappa_tilde^{l_tilde} factor!
    // Note: for K=0 M (l_free=[2,0,1], l_tilde=[0,0,2], sum_diff=-1) and
    // K=0 E (l_free=[1,0], l_tilde=[1,1], sum_diff=+1), sum_j l_tilde_j != sum_i l_i,
    // so stripping k^l (s-independent Frobenius normalization) is essential even for
    // equal-mass blocks (M0); otherwise GY picks up a spurious (l_tilde - l)/(2k^2) shift!
    // Setting u_reg(r_s) = Urot * diag(r_s^{l_tilde+1}) and u_free(r_s) = diag(r_s^{l_free+1})
    // makes the ratio EXACTLY equal to det(-Delta+s)/det(-Delta_0+s)!
    double ry_c_diag[MAXN], rdy_c_diag[MAXN];
    double ln_init_diff = 0.0, d_ln_init_diff = 0.0;
    for (int j = 0; j < N; ++j) {
        int lj = l_tilde[j];
        double k2j = 0.0;
        for (int i = 0; i < N; ++i) k2j += Urot[i*N+j] * Urot[i*N+j] * k2[i];
        // Leading regular Frobenius series: w_j(r) = r^{lj+1} [1 + (k2j + V0_jj) r^2 / (2(2lj+3)) + ...]
        //   => r w_j'/w_j = (lj + 1) + (k2j + V0_jj) r^2 / (2lj + 3) + O(r^4)
        //   => d/ds (r w_j'/w_j) = r^2 / (2lj + 3) + O(r^4)
        ry_c_diag[j] = (lj + 1.0) + (k2j + V0_rot[j*N+j]) * rs * rs / (2.0 * lj + 3.0);
        if (with_var) {
            rdy_c_diag[j] = rs * rs / (2.0 * lj + 3.0);
        }
        // Only the r^2 * s / (2(2l+3)) term depends on s (gives O(rs^2) -> 0)!
        ln_init_diff += (lj + 1.0) * std::log(rs) - ((lj + 1) * std::log(2.0) + std::lgamma(lj + 1.5) - 0.5 * std::log(PI))
                        + (k2j + V0_rot[j*N+j]) * rs * rs / (2.0 * (2.0 * lj + 3.0));
        if (with_var) {
            d_ln_init_diff += rs * rs / (2.0 * (2.0 * lj + 3.0));
        }
    }
    double Z[MAXN*MAXN] = {}, W[MAXN*MAXN] = {};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double s_y = 0.0, s_dy = 0.0;
            for (int k = 0; k < N; ++k) {
                s_y += Urot[i*N+k] * ry_c_diag[k] * Urot[j*N+k];
                if (with_var) s_dy += Urot[i*N+k] * rdy_c_diag[k] * Urot[j*N+k];
            }
            Z[i*N+j] = s_y;
            W[i*N+j] = s_dy;
        }
    // Subtract free r*y_0(rs) and r*dy_0/ds(rs) using the SAME s-independent Frobenius normalization
    for (int i = 0; i < N; ++i) {
        int li = l_free[i];
        Z[i*N+i] -= ((li + 1.0) + k2[i] * rs * rs / (2.0 * li + 3.0));
        ln_init_diff -= ((li + 1.0) * std::log(rs) - ((li + 1) * std::log(2.0) + std::lgamma(li + 1.5) - 0.5 * std::log(PI))
                         + k2[i] * rs * rs / (2.0 * (2.0 * li + 3.0)));
        if (with_var) {
            W[i*N+i] -= rs * rs / (2.0 * li + 3.0);
            d_ln_init_diff -= rs * rs / (2.0 * (2.0 * li + 3.0));
        }
    }
    // Also add exact O(rs^2) off-diagonal Frobenius term for Z if needed (small at rs=1e-3).

    // Mesh in x = ln(r) — smooth everywhere AND strictly RK4-stable!
    // Stability condition for dZ/dx = (1 - 2*ry0) Z + ...:
    //   max(dx * (2*K + 3 + 2*kmax*r)) <= 1.25  (RK4 real-axis stability limit is 2.785!).
    double kmax = kappa[0];
    for (int i = 1; i < N; ++i) if (kappa[i] > kmax) kmax = kappa[i];
    double r_mid = std::min(4.0, r_max);
    double ln_core = std::log(r_mid / rs);
    int eff_core = std::max(n_steps_core, static_cast<int>(std::ceil(ln_core * (2.0 * K + 3.0 + 2.0 * kmax * r_mid) / 1.25)));
    double ln_tail = (r_max > r_mid) ? std::log(r_max / r_mid) : 0.0;
    // Wait: in the tail [r_mid, r_max], using uniform dr gives dr <= 0.5 / kmax AND dx <= 1.25 / (2*K + 3);
    // using uniform x = ln(r) in the tail is even BETTER when K is large and kmax is small!
    // Pick uniform x = ln(r) across [rs, r_max] with step adapted per-region:
    // Actually split at r_mid with geometric spacing in [r_mid, r_max] too, requiring
    //   dx_tail * (2*K + 3) <= 1.25  AND  dr_max * (2*kmax) <= 1.0!
    int eff_tail_k = static_cast<int>(std::ceil(ln_tail * (2.0 * K + 3.0) / 1.25));
    int eff_tail_m = static_cast<int>(std::ceil((r_max - r_mid) * (2.0 * kmax) / 1.0));
    int eff_tail = (r_max > r_mid) ? std::max({n_steps_tail, eff_tail_k, eff_tail_m, 100}) : 0;
    // Cap only against absurd accidental inputs
    if (eff_core > 20000) eff_core = 20000;
    if (eff_tail > 20000) eff_tail = 20000;
    int n_tot = eff_core + eff_tail;
    std::vector<double> rg(n_tot + 1);
    double ratio = std::pow(r_mid / rs, 1.0 / eff_core);
    rg[0] = rs;
    for (int i = 1; i <= eff_core; ++i) rg[i] = rs * std::pow(ratio, i);
    if (eff_tail > 0) {
        // Hybrid geometric spacing in [r_mid, r_max] so dx_tail is bounded at r_mid!
        // Specifically: dr_max <= r_max * dx_tail; using pure geometric guarantees
        //   dx_tail * (2*K + 3) <= 1.25, and if we take max(eff_tail_k, int(ln_tail * 2*kmax*r_max / 1.0)) ->
        //   better: integrate uniform x up to r_sw = max(r_mid, (K+1)/kmax), then uniform r to r_max!
        double r_sw = std::min(r_max, std::max(r_mid, (K + 1.5) / kmax));
        int n1 = (r_sw > r_mid) ? std::max(50, static_cast<int>(std::ceil(std::log(r_sw / r_mid) * (2.0 * K + 3.0 + 2.0 * kmax * r_sw) / 1.25))) : 0;
        int n2 = (r_max > r_sw) ? std::max(50, static_cast<int>(std::ceil((r_max - r_sw) * (2.0 * kmax + (2.0 * K + 3.0) / r_sw) / 1.25))) : 0;
        if (n1 + n2 > 24000) { n1 = std::min(n1, 12000); n2 = std::min(n2, 12000); }
        eff_tail = n1 + n2;
        n_tot = eff_core + eff_tail;
        rg.resize(n_tot + 1);
        double rat1 = (n1 > 0) ? std::pow(r_sw / r_mid, 1.0 / n1) : 1.0;
        for (int i = 1; i <= n1; ++i) rg[eff_core + i] = r_mid * std::pow(rat1, i);
        for (int i = 1; i <= n2; ++i) rg[eff_core + n1 + i] = r_sw + (r_max - r_sw) * (double(i) / n2);
    }

    auto rhs = [&](double rr, const double Zc[MAXN*MAXN], const double Wc[MAXN*MAXN],
                   double dZdx[MAXN*MAXN], double dWdx[MAXN*MAXN]) {
        double fv, fpv, Hv, Hpv, dvg, dvh;
        bg.eval(rr, fv, fpv, Hv, Hpv, dvg, dvh);
        double Vpot[MAXN*MAXN];
        eval_potential(sector, K, rr, fv, fpv, Hv, Hpv, dvg, dvh, N, Vpot);
        double ry0[MAXN], rdy0[MAXN];
        for (int i = 0; i < N; ++i) {
            int li = l_free[i];
            double ki = kappa[i];
            double z = ki * rr;
            double dli = dlog_il(li, z);
            ry0[i] = 1.0 + z * dli;
            if (with_var) {
                double d2li = 1.0 + li * (li + 1.0) / (z * z) - (2.0 / z) * dli;
                rdy0[i] = (0.5 * rr / ki) * (dli + z * (d2li - dli * dli));
            }
        }
        double r2 = rr * rr;
        // dZ/dx = Z + r^2 V - (ry0 Z + Z ry0) - Z^2
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                double z2 = 0.0;
                for (int k = 0; k < N; ++k) z2 += Zc[i*N+k] * Zc[k*N+j];
                dZdx[i*N+j] = (1.0 - ry0[i] - ry0[j]) * Zc[i*N+j] + r2 * Vpot[i*N+j] - z2;
            }
        }
        if (with_var) {
            // dW/dx = (1 - ry0_i - ry0_j) W_ij - (rdy0_i + rdy0_j) Z_ij - (Z W + W Z)_ij
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    double zw = 0.0;
                    for (int k = 0; k < N; ++k) zw += Zc[i*N+k] * Wc[k*N+j] + Wc[i*N+k] * Zc[k*N+j];
                    dWdx[i*N+j] = (1.0 - ry0[i] - ry0[j]) * Wc[i*N+j] - (rdy0[i] + rdy0[j]) * Zc[i*N+j] - zw;
                }
            }
        }
    };

    // Integrate in x = ln(r) with RK4 AND Simpson-like (exact RK4 quadrature of Tr(Z), Tr(W))!
    double int_Z = 0.0, int_W = 0.0;
    int n_nn = N * N;
    double k1Z[MAXN*MAXN], k1W[MAXN*MAXN], k2Z[MAXN*MAXN], k2W[MAXN*MAXN];
    double k3Z[MAXN*MAXN], k3W[MAXN*MAXN], k4Z[MAXN*MAXN], k4W[MAXN*MAXN];
    double tZ[MAXN*MAXN], tW[MAXN*MAXN];
    auto trace = [&](const double M[MAXN*MAXN]) {
        double tr = 0.0;
        for (int i = 0; i < N; ++i) tr += M[i*N+i];
        return tr;
    };

    for (int step = 0; step < n_tot; ++step) {
        double r0 = rg[step], r1 = rg[step + 1];
        double dx = std::log(r1 / r0);
        double rm = std::sqrt(r0 * r1);
        double dx2 = 0.5 * dx, dx6 = dx / 6.0;

        double tr0Z = trace(Z), tr0W = with_var ? trace(W) : 0.0;
        rhs(r0, Z, W, k1Z, k1W);
        for (int i = 0; i < n_nn; ++i) {
            tZ[i] = Z[i] + dx2 * k1Z[i];
            if (with_var) tW[i] = W[i] + dx2 * k1W[i];
        }
        double tr1Z = trace(tZ), tr1W = with_var ? trace(tW) : 0.0;
        rhs(rm, tZ, tW, k2Z, k2W);
        for (int i = 0; i < n_nn; ++i) {
            tZ[i] = Z[i] + dx2 * k2Z[i];
            if (with_var) tW[i] = W[i] + dx2 * k2W[i];
        }
        double tr2Z = trace(tZ), tr2W = with_var ? trace(tW) : 0.0;
        rhs(rm, tZ, tW, k3Z, k3W);
        for (int i = 0; i < n_nn; ++i) {
            tZ[i] = Z[i] + dx * k3Z[i];
            if (with_var) tW[i] = W[i] + dx * k3W[i];
        }
        double tr3Z = trace(tZ), tr3W = with_var ? trace(tW) : 0.0;
        rhs(r1, tZ, tW, k4Z, k4W);
        for (int i = 0; i < n_nn; ++i) {
            Z[i] += dx6 * (k1Z[i] + 2.0*k2Z[i] + 2.0*k3Z[i] + k4Z[i]);
            if (with_var) W[i] += dx6 * (k1W[i] + 2.0*k2W[i] + 2.0*k3W[i] + k4W[i]);
            if (!std::isfinite(Z[i]) || std::abs(Z[i]) > 1e6 * (K + 10)) return false;
        }
        // RK4 exact integral of Tr(Z), Tr(W) along the step (treating them as state vars I' = Tr(Z))!
        int_Z += dx6 * (tr0Z + 2.0 * tr1Z + 2.0 * tr2Z + tr3Z);
        if (with_var) int_W += dx6 * (tr0W + 2.0 * tr1W + 2.0 * tr2W + tr3W);
    }

    // Small analytic tail from r_max to infinity: Z(r)/r ~ (Z(R)/R) e^{-2 kappa (r - R)}
    double tail_Z = 0.0, tail_W = 0.0;
    for (int i = 0; i < N; ++i) {
        double dy = Z[i*N+i] / r_max;
        tail_Z += dy / (2.0 * kappa[i]);
        if (with_var) {
            double dw = W[i*N+i] / r_max;
            tail_W += dw / (2.0 * kappa[i]) - dy / (4.0 * kappa[i] * kappa[i] * kappa[i]);
        }
    }
    out_ln_det = ln_init_diff + int_Z + tail_Z;
    out_F_nu = with_var ? (d_ln_init_diff + int_W + tail_W) : 0.0;
    return true;
}

}  // namespace

extern "C" {

// Evaluate single channel using Riccati (preferred) with automatic fallback to GY matrix for poles (e.g. M0).
void bj_eval_channel_riccati(
    int n_grid,
    const double* r, const double* f, const double* fp,
    const double* H, const double* Hp,
    const double* dVG, const double* dVH,
    double m_H_sq,
    int sector, int K, double nu,
    double r_start, double r_max,
    int n_steps_core, int n_steps_tail,
    int with_var,
    double* out
) {
    BgGrid bg{n_grid, r[n_grid - 1], r, f, fp, H, Hp, dVG, dVH, m_H_sq};
    double ln_det = 0.0, F_nu = 0.0;
    bool ok = solve_channel_riccati(bg, sector, K, nu, r_start, r_max, n_steps_core, n_steps_tail, with_var != 0, ln_det, F_nu);
    out[0] = ln_det;
    out[1] = ok ? 1.0 : 0.0;
    out[2] = F_nu;
    out[3] = 0.0;
}

// Compute sum_{K=0}^{K_max} (2K+1) * (F_M + F_E + fp_weight * F_FP) at a single nu!
// Uses exact Riccati for all pole-free channels and GY matrix for M0 (or any channel with a pole).
void bj_eval_F_terms_riccati(
    int n_grid,
    const double* r, const double* f, const double* fp,
    const double* H, const double* Hp,
    const double* dVG, const double* dVH,
    double m_H_sq,
    double nu,
    int K_max,
    double fp_weight,
    double r_start, double r_max,
    int n_steps_core, int n_steps_tail,
    double* out_terms,
    double* out_M,
    double* out_E,
    double* out_FP
) {
    BgGrid bg{n_grid, r[n_grid - 1], r, f, fp, H, Hp, dVG, dVH, m_H_sq};
    for (int K = 0; K <= K_max; ++K) {
        double ld, Fm = 0.0, Fe = 0.0, Fp = 0.0;
        int sg, fl;
        if (!solve_channel_riccati(bg, 0, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, Fm)) {
            solve_channel_internal(bg, 0, K, nu, r_start, r_max, std::max(n_steps_core, 600), std::max(n_steps_tail, 1000), true, ld, sg, Fm, fl);
        }
        if (!solve_channel_riccati(bg, 1, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, Fe)) {
            solve_channel_internal(bg, 1, K, nu, r_start, r_max, std::max(n_steps_core, 600), std::max(n_steps_tail, 1000), true, ld, sg, Fe, fl);
        }
        if (!solve_channel_riccati(bg, 2, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, Fp)) {
            solve_channel_internal(bg, 2, K, nu, r_start, r_max, std::max(n_steps_core, 600), std::max(n_steps_tail, 1000), true, ld, sg, Fp, fl);
        }
        double mult = static_cast<double>(2 * K + 1);
        out_M[K] = Fm;
        out_E[K] = Fe;
        out_FP[K] = Fp;
        out_terms[K] = mult * (Fm + Fe + fp_weight * Fp);
    }
}

// Evaluate single channel (sector: 0=M, 1=E, 2=FP).
// out[0] = ln|det/det0|, out[1] = sign, out[2] = F_{sigma K}(nu), out[3] = n_flips.
void bj_eval_channel(
    int n_grid,
    const double* r, const double* f, const double* fp,
    const double* H, const double* Hp,
    const double* dVG, const double* dVH,
    double m_H_sq,
    int sector, int K, double nu,
    double r_start, double r_max,
    int n_steps_core, int n_steps_tail,
    int with_var,
    double* out
) {
    BgGrid bg{n_grid, r[n_grid - 1], r, f, fp, H, Hp, dVG, dVH, m_H_sq};
    double ln_det = 0.0, F_nu = 0.0;
    int sgn = 1, flips = 0;
    solve_channel_internal(bg, sector, K, nu, r_start, r_max, n_steps_core, n_steps_tail, with_var != 0, ln_det, sgn, F_nu, flips);
    out[0] = ln_det;
    out[1] = static_cast<double>(sgn);
    out[2] = F_nu;
    out[3] = static_cast<double>(flips);
}

// Compute sum_{K=0}^{K_max} (2K+1) * (F_M + F_E + fp_weight * F_FP) at a single nu!
// (fp_weight = -1.0 for 4D static BJ93/94, -2.0 for 3D SU(2)-Higgs EFT.)
// Also returns per-K terms in out_terms[0..K_max].
void bj_eval_F_terms(
    int n_grid,
    const double* r, const double* f, const double* fp,
    const double* H, const double* Hp,
    const double* dVG, const double* dVH,
    double m_H_sq,
    double nu,
    int K_max,
    double fp_weight,
    double r_start, double r_max,
    int n_steps_core, int n_steps_tail,
    double* out_terms,
    double* out_M,
    double* out_E,
    double* out_FP
) {
    BgGrid bg{n_grid, r[n_grid - 1], r, f, fp, H, Hp, dVG, dVH, m_H_sq};
    for (int K = 0; K <= K_max; ++K) {
        double ld, Fm, Fe, Fp;
        int sg, fl;
        solve_channel_internal(bg, 0, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, sg, Fm, fl);
        solve_channel_internal(bg, 1, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, sg, Fe, fl);
        solve_channel_internal(bg, 2, K, nu, r_start, r_max, n_steps_core, n_steps_tail, true, ld, sg, Fp, fl);
        double mult = static_cast<double>(2 * K + 1);
        out_M[K] = Fm;
        out_E[K] = Fe;
        out_FP[K] = Fp;
        out_terms[K] = mult * (Fm + Fe + fp_weight * Fp);
    }
}

// Compute exact tadpole F_tad(nu) analytically (for any scalar potential using dVG, dVH!).
// Note: in BJ93 (4D static, fp_weight=-1):
//   gauge+ghost = 6*(H^2-1) with m=1  (9 spatial + 3 temporal - 6 ghost = 6)
//   Goldstones  = 3*(dVG + H^2 - 1) with m=1
//   Higgs       = 1*(dVH) with m=m_H
// In 3D EFT (no A_0, fp_weight=-2):
//   gauge+ghost = 3*(H^2-1) with m=1  (9 spatial - 6 ghost = 3)
//   Goldstones  = 3*(dVG + H^2 - 1) with m=1
//   Higgs       = 1*(dVH) with m=m_H
// Recall: F_tad(nu) = -0.5 * int_0^inf dr r^2 [ c_W / kappa_W + c_H / kappa_H ]
//   Check sign! d/d(nu^2) ln det(-Delta + nu^2) = Tr[1/(-Delta + nu^2)]!
//   And Tr[V / (-Delta_0 + nu^2)^2] = -d/d(nu^2) Tr[V / (-Delta_0 + nu^2)]
//     = -d/d(nu^2) [ -sqrt(m^2+nu^2)/(4*pi) ] = +1/(8*pi*sqrt(m^2+nu^2))!
//   Multiply by 4*pi (from int d^3x = 4*pi int dr r^2): +0.5 / kappa!
//   Check BJ eq. (Ftad): F_tad(nu) = -0.5 * int dr r^2 (H^2-1) [...] because BJ had F = -d/ds ln det!
//   Here our F_nu = +d/ds ln det, so our F_tad_nu = +0.5 * int dr r^2 [ c_W/kW + c_H/kH ]!
double bj_eval_potential_test(
    int sector, int K, double r, double f, double fp, double H, double Hp, double dVG, double dVH, double m_H, double* out_V
) {
    int N; double m[MAXN]; int l[MAXN];
    channel_specs(sector, K, m_H, N, m, l);
    eval_potential(sector, K, r, f, fp, H, Hp, dVG, dVH, N, out_V);
    return static_cast<double>(N);
}

}  // extern "C"
