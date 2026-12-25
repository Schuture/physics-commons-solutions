// Independent 3-body nonadiabatic variational solver for H2+ and HD+ (L=0, v=0,1)
// using Korobov's exponential basis with complex internuclear exponents
// exp(-a*r1 - b*r2 - (c + i*d)*r12) in GCC __float128 (__complex128) precision.
//
// Exact perimetric coordinates:
//   r1 = v + w,  r2 = u + w,  r12 = u + v,  Jacobian = 2
//   A = b + c + b' + c',  B = c + a + c' + a',  C = a + b + a' + b'
//   <phi'|f|phi> = 2 * int_0^inf du dv dw r1*r2*r12 * f * exp(-Au - Bv - Cw)
//   <phi'|pi delta(r1)|phi> = 1 / A^3,  <phi'|pi delta(r2)|phi> = 1 / B^3
//
// Compile: g++ -O3 -std=c++17 -fext-numeric-literals submission/PC-015737/verify_3body_contact.cpp -lquadmath -o submission/PC-015737/verify_3body_contact
// Run (1 thread): ./submission/PC-015737/verify_3body_contact

#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>

using qf = __float128;
using qc = __complex128;

static inline qc make_qc(qf r, qf i = 0) {
    qc z;
    __real__ z = r;
    __imag__ z = i;
    return z;
}

static inline qf qabs(qf x) { return x < 0 ? -x : x; }
static inline qf qcabs(qc z) { return cabsq(z); }
static inline qc qconj(qc z) { return make_qc(__real__ z, -__imag__ z); }

// Print __float128
static std::string qstr(qf x, int prec = 14) {
    char buf[128];
    quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, x);
    return std::string(buf);
}

// Compute sum_{p,q,r} coeff * p! q! r! / (A^{p+1} B^{q+1} C^{r+1}) for a fixed monomial table!
struct Mono { int p, q, r; int c; };

// Build exact monomial list of a polynomial of (u, v, w) using brute-force small dense 5x5x5 array.
struct Poly3 {
    int a[5][5][5] = {};
    void add(int p, int q, int r, int c) { a[p][q][r] += c; }
    static Poly3 mono(int p, int q, int r, int c = 1) { Poly3 P; P.a[p][q][r] = c; return P; }
    Poly3 operator+(const Poly3& o) const {
        Poly3 R;
        for (int i=0;i<5;++i) for (int j=0;j<5;++j) for (int k=0;k<5;++k) R.a[i][j][k] = a[i][j][k] + o.a[i][j][k];
        return R;
    }
    Poly3 operator-(const Poly3& o) const {
        Poly3 R;
        for (int i=0;i<5;++i) for (int j=0;j<5;++j) for (int k=0;k<5;++k) R.a[i][j][k] = a[i][j][k] - o.a[i][j][k];
        return R;
    }
    Poly3 operator*(const Poly3& o) const {
        Poly3 R;
        for (int i1=0;i1<5;++i1) for (int j1=0;j1<5;++j1) for (int k1=0;k1<5;++k1) if (a[i1][j1][k1])
          for (int i2=0;i2<5;++i2) for (int j2=0;j2<5;++j2) for (int k2=0;k2<5;++k2) if (o.a[i2][j2][k2])
            R.a[i1+i2][j1+j2][k1+k2] += a[i1][j1][k1] * o.a[i2][j2][k2];
        return R;
    }
    std::vector<Mono> to_list() const {
        std::vector<Mono> v;
        for (int i=0;i<5;++i) for (int j=0;j<5;++j) for (int k=0;k<5;++k)
            if (a[i][j][k]) v.push_back({i, j, k, a[i][j][k]});
        return v;
    }
};

struct Tables {
    std::vector<Mono> S, V1, V2, V12, R2C1R, R1C2R, R12C12;
    qf fact[5];
    Tables() {
        fact[0] = 1; for (int i=1;i<5;++i) fact[i] = fact[i-1] * i;
        Poly3 U = Poly3::mono(1,0,0), V = Poly3::mono(0,1,0), W = Poly3::mono(0,0,1);
        Poly3 r1 = V + W, r2 = U + W, r12 = U + V;
        Poly3 r1r2r12 = r1 * r2 * r12;
        // 2 * c12 = r1^2 + r2^2 - r12^2; multiply by 2 via Poly3 int coeffs!
        // Overall factor 2 from Jacobian cancels 1/2 in c12, c1R, c2R!
        // So: S_poly = 2 * r1*r2*r12, R12C12_poly = r12 * (r1^2 + r2^2 - r12^2)
        //     R2C1R_poly = r2 * (r1^2 + r12^2 - r2^2)
        //     R1C2R_poly = -r1 * (r2^2 + r12^2 - r1^2)   [since r2.r12 = -(r2^2+r12^2-r1^2)/2]
        Poly3 two = Poly3::mono(0,0,0,2);
        S      = (two * r1r2r12).to_list();
        V1     = (two * r2 * r12).to_list();
        V2     = (two * r1 * r12).to_list();
        V12    = (two * r1 * r2).to_list();
        R12C12 = (r12 * (r1*r1 + r2*r2 - r12*r12)).to_list();
        R2C1R  = (r2  * (r1*r1 + r12*r12 - r2*r2)).to_list();
        R1C2R  = (Poly3::mono(0,0,0,-1) * r1 * (r2*r2 + r12*r12 - r1*r1)).to_list();
    }
    inline qc eval(const std::vector<Mono>& L, const qc iA[5], const qc iB[5], const qc iC[5]) const {
        qc s = make_qc(0);
        for (const auto& m : L) {
            qf w = qf(m.c) * fact[m.p] * fact[m.q] * fact[m.r];
            s += w * (iA[m.p] * iB[m.q] * iC[m.r]);
        }
        return s;
    }
};

struct BasisFn {
    qf a, b, c, d; // exp(-a*r1 - b*r2 - (c + i*d)*r12); kind=0 -> Re (cos), kind=1 -> Im (sin)
    int kind;      // 0 = cos(d*r12), 1 = sin(d*r12)
};

struct PairInt {
    qc s, h, d1, d2;
};

// Raw integral for exp(-a'r1 - b'r2 - g'r12) * exp(-a r1 - b r2 - g r12) (no conj yet; pass conj'd left!)
static inline PairInt raw_elem(const Tables& T,
                               qf ap, qf bp, qc gp,
                               qf a,  qf b,  qc g,
                               qf inv_m1, qf inv_m2, qf inv_me) {
    qc A = bp + gp + b + g;
    qc B = gp + ap + g + a;
    qc C = make_qc(ap + bp + a + b);
    qc iA[5], iB[5], iC[5];
    iA[0] = make_qc(1) / A; iB[0] = make_qc(1) / B; iC[0] = make_qc(1) / C;
    for (int k=1;k<5;++k) { iA[k] = iA[k-1]*iA[0]; iB[k] = iB[k-1]*iB[0]; iC[k] = iC[k-1]*iC[0]; }
    qc s   = T.eval(T.S, iA, iB, iC);
    qc v1  = T.eval(T.V1, iA, iB, iC);
    qc v2  = T.eval(T.V2, iA, iB, iC);
    qc v12 = T.eval(T.V12, iA, iB, iC);
    qc r12c = T.eval(T.R12C12, iA, iB, iC);
    qc r2c  = T.eval(T.R2C1R,  iA, iB, iC);
    qc r1c  = T.eval(T.R1C2R,  iA, iB, iC);
    // Korobov symmetric kinetic energy:
    // 2T = inv_m1 * p1^2 + inv_m2 * p2^2 + inv_me * pe^2
    qc p1 = (ap*a + gp*g)*s + (ap*g + gp*a)*r2c;
    qc p2 = (bp*b + gp*g)*s - (bp*g + gp*b)*r1c;
    qc pe = (ap*a + bp*b)*s + (ap*b + a*bp)*r12c;
    qc h = qf(0.5) * (inv_m1*p1 + inv_m2*p2 + inv_me*pe) - v1 - v2 + v12;
    qc d1 = iA[2]; // 1 / A^3
    qc d2 = iB[2]; // 1 / B^3
    return {s, h, d1, d2};
}

// Compute real symmetric matrix element between real basis functions (cos or sin)
// cos(d*r) = (e^{idr} + e^{-idr})/2, sin(d*r) = (e^{idr} - e^{-idr})/(2i).
// Using g_L = c_L +/- i d_L and g_R = c_R +/- i d_R, only 2 evaluations needed (conj symmetry)!
static inline void real_elem(const Tables& T, const BasisFn& L, const BasisFn& R,
                             qf inv_m1, qf inv_m2, qf inv_me,
                             qf& outS, qf& outH, qf& outD1, qf& outD2) {
    // e_p = raw(g_L=cL+idL, g_R=cR+idR), e_m = raw(g_L=cL+idL, g_R=cR-idR)
    qc gp = make_qc(L.c, L.d);
    qc gm = make_qc(R.c, -R.d);
    qc gq = make_qc(R.c,  R.d);
    if (L.d == 0 && R.d == 0) {
        auto p = raw_elem(T, L.a, L.b, make_qc(L.c), R.a, R.b, make_qc(R.c), inv_m1, inv_m2, inv_me);
        outS = __real__ p.s; outH = __real__ p.h; outD1 = __real__ p.d1; outD2 = __real__ p.d2;
        return;
    }
    auto p1 = raw_elem(T, L.a, L.b, gp, R.a, R.b, gq, inv_m1, inv_m2, inv_me); // (+,+)
    auto p2 = raw_elem(T, L.a, L.b, gp, R.a, R.b, gm, inv_m1, inv_m2, inv_me); // (+,-)
    // Combine:
    // (cos,cos) = 1/2 Re(p1 + p2)
    // (sin,sin) = 1/2 Re(p2 - p1)
    // (cos,sin) = 1/2 Im(p1 - p2)
    // (sin,cos) = 1/2 Im(p1 + p2)
    qf cS, cH, cD1, cD2;
    if (L.kind == 0 && R.kind == 0) {
        cS  = qf(0.5) * (__real__ p1.s  + __real__ p2.s);
        cH  = qf(0.5) * (__real__ p1.h  + __real__ p2.h);
        cD1 = qf(0.5) * (__real__ p1.d1 + __real__ p2.d1);
        cD2 = qf(0.5) * (__real__ p1.d2 + __real__ p2.d2);
    } else if (L.kind == 1 && R.kind == 1) {
        cS  = qf(0.5) * (__real__ p2.s  - __real__ p1.s);
        cH  = qf(0.5) * (__real__ p2.h  - __real__ p1.h);
        cD1 = qf(0.5) * (__real__ p2.d1 - __real__ p1.d1);
        cD2 = qf(0.5) * (__real__ p2.d2 - __real__ p1.d2);
    } else if (L.kind == 0 && R.kind == 1) {
        cS  = qf(0.5) * (__imag__ p1.s  - __imag__ p2.s);
        cH  = qf(0.5) * (__imag__ p1.h  - __imag__ p2.h);
        cD1 = qf(0.5) * (__imag__ p1.d1 - __imag__ p2.d1);
        cD2 = qf(0.5) * (__imag__ p1.d2 - __imag__ p2.d2);
    } else {
        cS  = qf(0.5) * (__imag__ p1.s  + __imag__ p2.s);
        cH  = qf(0.5) * (__imag__ p1.h  + __imag__ p2.h);
        cD1 = qf(0.5) * (__imag__ p1.d1 + __imag__ p2.d1);
        cD2 = qf(0.5) * (__imag__ p1.d2 + __imag__ p2.d2);
    }
    outS = cS; outH = cH; outD1 = cD1; outD2 = cD2;
}

// Cholesky L L^T = S (returns false if not PD)
static bool cholesky(int n, const std::vector<qf>& S, std::vector<qf>& L) {
    L.assign((size_t)n * n, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            qf sum = S[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) sum -= L[(size_t)i * n + k] * L[(size_t)j * n + k];
            if (i == j) {
                if (sum <= qf(1e-30Q)) return false;
                L[(size_t)i * n + j] = sqrtq(sum);
            } else {
                L[(size_t)i * n + j] = sum / L[(size_t)j * n + j];
            }
        }
    }
    return true;
}

// Transform H -> L^{-1} H L^{-T} (in place into A)
static void transform_gen(int n, const std::vector<qf>& L, const std::vector<qf>& H, std::vector<qf>& A) {
    // Step 1: Y = L^{-1} H (solve L Y[:,j] = H[:,j])
    std::vector<qf> Y((size_t)n * n, 0);
    for (int i = 0; i < n; ++i) {
        qf invD = qf(1) / L[(size_t)i * n + i];
        for (int j = 0; j < n; ++j) {
            qf s = H[(size_t)i * n + j];
            for (int k = 0; k < i; ++k) s -= L[(size_t)i * n + k] * Y[(size_t)k * n + j];
            Y[(size_t)i * n + j] = s * invD;
        }
    }
    // Step 2: A = Y L^{-T} (solve L A[i,:]^T = Y[i,:]^T)
    A.assign((size_t)n * n, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            qf s = Y[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) s -= L[(size_t)j * n + k] * A[(size_t)i * n + k];
            qf v = s / L[(size_t)j * n + j];
            A[(size_t)i * n + j] = v;
            A[(size_t)j * n + i] = v;
        }
    }
}

// Householder tridiagonalization + QL eigenvalue solver for symmetric n x n matrix A (accumulating eigenvectors)
static void tridiag_ql(int n, std::vector<qf>& z, std::vector<qf>& d, std::vector<qf>& e) {
    d.assign(n, 0); e.assign(n, 0);
    for (int i = n - 1; i >= 1; --i) {
        int l = i - 1;
        qf h = 0, scale = 0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += qabs(z[(size_t)i * n + k]);
            if (scale == 0) {
                e[i] = z[(size_t)i * n + l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    z[(size_t)i * n + k] /= scale;
                    h += z[(size_t)i * n + k] * z[(size_t)i * n + k];
                }
                qf f = z[(size_t)i * n + l];
                qf g = (f >= 0 ? -sqrtq(h) : sqrtq(h));
                e[i] = scale * g;
                h -= f * g;
                z[(size_t)i * n + l] = f - g;
                f = 0;
                for (int j = 0; j <= l; ++j) {
                    z[(size_t)j * n + i] = z[(size_t)i * n + j] / h;
                    g = 0;
                    for (int k = 0; k <= j; ++k) g += z[(size_t)j * n + k] * z[(size_t)i * n + k];
                    for (int k = j + 1; k <= l; ++k) g += z[(size_t)k * n + j] * z[(size_t)i * n + k];
                    e[j] = g / h;
                    f += e[j] * z[(size_t)i * n + j];
                }
                qf hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = z[(size_t)i * n + j];
                    g = e[j] - hh * f;
                    e[j] = g;
                    for (int k = 0; k <= j; ++k)
                        z[(size_t)j * n + k] -= (f * e[k] + g * z[(size_t)i * n + k]);
                }
            }
        } else {
            e[i] = z[(size_t)i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0; e[0] = 0;
    for (int i = 0; i < n; ++i) {
        int l = i;
        if (d[i] != 0) {
            for (int j = 0; j < l; ++j) {
                qf g = 0;
                for (int k = 0; k < l; ++k) g += z[(size_t)i * n + k] * z[(size_t)k * n + j];
                for (int k = 0; k < l; ++k) z[(size_t)k * n + j] -= g * z[(size_t)k * n + i];
            }
        }
        d[i] = z[(size_t)i * n + i];
        z[(size_t)i * n + i] = 1;
        for (int j = 0; j < l; ++j) { z[(size_t)j * n + i] = 0; z[(size_t)i * n + j] = 0; }
    }
    // tqli
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0;
    qf eps = qf(1e-32Q);
    for (int l = 0; l < n; ++l) {
        int iter = 0, m;
        do {
            for (m = l; m < n - 1; ++m) {
                qf dd = qabs(d[m]) + qabs(d[m + 1]);
                if (qabs(e[m]) <= eps * dd) break;
            }
            if (m != l) {
                if (++iter > 120) { std::fprintf(stderr, "tqli nonconv\n"); std::exit(1); }
                qf g = (d[l + 1] - d[l]) / (2 * e[l]);
                qf r = hypotq(g, qf(1));
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? r : -r));
                qf s = 1, c = 1, p = 0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    qf f = s * e[i];
                    qf b = c * e[i];
                    r = hypotq(f, g);
                    e[i + 1] = r;
                    if (r == 0) { d[i + 1] -= p; e[m] = 0; break; }
                    s = f / r; c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; ++k) {
                        f = z[(size_t)k * n + i + 1];
                        z[(size_t)k * n + i + 1] = s * z[(size_t)k * n + i] + c * f;
                        z[(size_t)k * n + i]     = c * z[(size_t)k * n + i] - s * f;
                    }
                }
                if (r == 0 && i >= l) continue;
                d[l] -= p; e[l] = g; e[m] = 0;
            }
        } while (m != l);
    }
}

// Deterministic quasi-random Halton / Korobov generator (Korobov 2000!)
static qf krand(int i, int prime) {
    qf x = qf(0.5Q) * i * (i + 1) * sqrtq(qf(prime));
    return x - floorq(x);
}

static std::vector<BasisFn> make_basis(int n_pairs, bool sym_h2p) {
    // Optimized Korobov (2000) quasi-random exponential basis for H2+/HD+ (L=0, v=0,1).
    // Uses ~1s_sigma_g electronic envelope (a, b ~ 0.0..1.5 with a+b ~ 0.8..2.2, plus
    // cusp-resolving tight exponents) and small/negative c + oscillatory d up to ~18
    // to represent the Gaussian nuclear wavefunction peaked at R ~ 2.0 a.u.!
    // For HD+ (sym_h2p == false), include BOTH (a,b) and swapped (b,a) so the dominant
    // symmetric component converges just as fast as H2+, while leaving coefficients free
    // to capture the ~0.00096 nonadiabatic proton-deuteron asymmetry!
    std::vector<BasisFn> B;
    for (int i = 1; i <= n_pairs; ++i) {
        qf r1 = krand(i, 2), r2 = krand(i, 3), r3 = krand(i, 5), r4 = krand(i, 7);
        int blk = i % 4;
        qf a, b, c, d;
        if (blk == 0) {
            // Exact near-1s_sigma_g electronic + nuclear wavepacket (cos & sin)
            a = qf(0.0Q) + qf(1.4Q) * r1;
            b = qf(0.5Q) + qf(1.3Q) * r2;
            c = qf(0.1Q) + qf(1.1Q) * r3;
            d = qf(1.0Q) + qf(10.0Q) * r4;
        } else if (blk == 1) {
            // High-frequency oscillatory in R (sharp nuclear localization near R=2 a.u.)
            a = qf(0.0Q) + qf(1.1Q) * r1;
            b = qf(0.6Q) + qf(1.2Q) * r2;
            c = qf(0.0Q) + qf(0.9Q) * r3;
            d = qf(6.0Q) + qf(14.0Q) * r4;
        } else if (blk == 2) {
            // Real cusp + medium-range electron-nucleus correlation
            a = qf(0.05Q) + qf(2.4Q) * r1 * r1;
            b = qf(0.6Q)  + qf(1.8Q) * r2;
            c = qf(0.05Q) + qf(1.6Q) * r3;
            d = qf(0.0Q);
        } else {
            // Negative-c peaked-R terms (exact exp(-c R) peaking around R=2 when paired with a,b)
            a = qf(0.45Q) + qf(1.1Q) * r1;
            b = qf(0.45Q) + qf(1.1Q) * r2;
            qf cmin = -std::min(a, b) + qf(0.25Q);
            c = cmin + (qf(0.6Q) - cmin) * r3;
            d = qf(0.5Q) + qf(8.0Q) * r4;
        }
        B.push_back({a, b, c, d, 0});
        if (d != 0) B.push_back({a, b, c, d, 1});
        if (!sym_h2p) {
            B.push_back({b, a, c, d, 0});
            if (d != 0) B.push_back({b, a, c, d, 1});
        }
    }
    return B;
}

static void run_system(const char* name, qf m1, qf m2, bool sym, const std::vector<int>& n_list, const Tables& T) {
    // Exact Korobov kinetic energy: 2T = (1/m1)*p1^2 + (1/m2)*p2^2 + (1/m_e)*pe^2 with m_e = 1!
    qf inv_m1 = qf(1) / m1;
    qf inv_m2 = qf(1) / m2;
    qf inv_me = qf(1);
    std::printf("\n=== %s (m1=%s, m2=%s, sym=%d) ===\n", name, qstr(m1, 6).c_str(), qstr(m2, 6).c_str(), (int)sym);
    for (int np : n_list) {
        auto B = make_basis(np, sym);
        int n = (int)B.size();
        // Filter out near-duplicates? Build S, H, D1, D2
        std::vector<qf> S((size_t)n*n, 0), H((size_t)n*n, 0), D1((size_t)n*n, 0), D2((size_t)n*n, 0);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                qf s, h, d1, d2;
                real_elem(T, B[i], B[j], inv_m1, inv_m2, inv_me, s, h, d1, d2);
                if (sym) {
                    // Add swapped R: (a,b) -> (b,a) (for identical nuclei, S_ij = <f_i + P f_i | f_j + P f_j>/2 = <f_i|f_j> + <f_i|P f_j>)
                    BasisFn Rs = {B[j].b, B[j].a, B[j].c, B[j].d, B[j].kind};
                    qf s2, h2, d12, d22;
                    real_elem(T, B[i], Rs, inv_m1, inv_m2, inv_me, s2, h2, d12, d22);
                    s += s2; h += h2; d1 += d12; d2 += d22;
                }
                S[(size_t)i*n+j] = S[(size_t)j*n+i] = s;
                H[(size_t)i*n+j] = H[(size_t)j*n+i] = h;
                D1[(size_t)i*n+j] = D1[(size_t)j*n+i] = d1;
                D2[(size_t)i*n+j] = D2[(size_t)j*n+i] = d2;
            }
        }
        std::vector<qf> L;
        if (!cholesky(n, S, L)) {
            std::printf("  N=%3d: Cholesky failed (near-linear dep)\n", n);
            continue;
        }
        std::vector<qf> A, evals, ework;
        transform_gen(n, L, H, A);
        tridiag_ql(n, A, evals, ework);
        // Find indices of lowest 2 eigenvalues
        std::vector<int> ord(n);
        for (int i=0;i<n;++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b){ return evals[a] < evals[b]; });
        std::printf("  N=%3d:\n", n);
        for (int st = 0; st < 2; ++st) {
            int idx = ord[st];
            // Back-transform eigenvector c = L^{-T} z[:,idx]
            std::vector<qf> c(n, 0);
            for (int i = n - 1; i >= 0; --i) {
                qf s = A[(size_t)i * n + idx];
                for (int k = i + 1; k < n; ++k) s -= L[(size_t)k * n + i] * c[k];
                c[i] = s / L[(size_t)i * n + i];
            }
            // Compute <D1>, <D2>, <S>
            qf norm = 0, v1 = 0, v2 = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    qf cij = c[i] * c[j];
                    norm += cij * S[(size_t)i*n+j];
                    v1   += cij * D1[(size_t)i*n+j];
                    v2   += cij * D2[(size_t)i*n+j];
                }
            }
            qf rho1 = v1 / norm, rho2 = v2 / norm;
            if (sym) {
                std::printf("    (v=%d,L=0): E=%s  rho_ep=%s\n", st, qstr(evals[idx], 13).c_str(), qstr(qf(0.5Q)*(rho1+rho2), 11).c_str());
            } else {
                std::printf("    (v=%d,L=0): E=%s  rho_ep=%s  rho_ed=%s  (ed-ep)=%s\n",
                            st, qstr(evals[idx], 13).c_str(), qstr(rho1, 11).c_str(), qstr(rho2, 11).c_str(), qstr(rho2-rho1, 8).c_str());
            }
        }
    }
}

int main() {
    Tables T;
    // CODATA 2022 mass ratios (exact matches to 2611.30481 & 2612.07783!)
    qf mp = 1836.152673426Q;
    qf md = 3670.482967655Q;
    std::vector<int> ns_h2 = {60, 110, 160, 200}; // actual N ~ 105, 193, 280, 350
    std::vector<int> ns_hd = {35, 60, 85, 105};    // actual N ~ 123, 210, 298, 368 (paired (a,b)+(b,a))
    run_system("H2+", mp, mp, true, ns_h2, T);
    run_system("HD+", mp, md, false, ns_hd, T);
    return 0;
}
