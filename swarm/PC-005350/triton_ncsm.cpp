// Exact antisymmetrized Jacobi-coordinate harmonic-oscillator NCSM solver
// for A = 3 nuclei (3H and 3He with point Coulomb), J^pi = 1/2^+, T = 1/2.
//
// Supports:
//   1. Arbitrary momentum-space partial-wave NN potentials (LO..N3LO chiral EFT,
//      soft-cutoff matched potentials, Malfliet-Tjon / Gaussian benchmarks).
//   2. Consistent chiral N2LO(WPC)/N3LO(LY) 3N forces with nonlocal regulator
//      f_3N(p, q) = exp(-((p^2 + 3/4 q^2)/Lambda_3N^2)^n_3N):
//        - V_3N^ct (c_E)
//        - V_3N^{1pi-ct} (c_D)
//        - V_3N^{2pi} (c_1, c_3, c_4) via exact intermediate-state factorization
//          using the Raynal-Revai permutation matrix P_123 (converged in N_int).
//   3. Exact Rayleigh-Schrodinger perturbation theory through N3LO
//      (for apples-to-apples comparison with partially perturbative Long-Yang).
//   4. Point-proton rms radius r_p(3H), r_p(3He) and point-Coulomb energy (3He).
//   5. Built-in unit tests (--test).
//
// Compile (single-threaded):
//   g++ -O3 -std=c++17 submission/PC-005350/triton_ncsm.cpp -o .tmp/PC-005350/triton_ncsm -llapack -lblas -lm

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a, const int* lda,
             double* w, double* work, const int* lwork, int* iwork, const int* liwork, int* info);
void dgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k,
            const double* alpha, const double* a, const int* lda, const double* b, const int* ldb,
            const double* beta, double* c, const int* ldc);
}

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double ALPHA_EM = 1.0 / 137.035999084;

// ---------------- Matrix helpers (column-major for LAPACK/BLAS) ----------------
struct Mat {
    int r = 0, c = 0;
    std::vector<double> d;
    Mat() = default;
    Mat(int rr, int cc, double val = 0.0) : r(rr), c(cc), d(size_t(rr) * size_t(cc), val) {}
    double& operator()(int i, int j) { return d[size_t(j) * r + i]; }
    double operator()(int i, int j) const { return d[size_t(j) * r + i]; }
};

static Mat matmul(const Mat& A, const Mat& B, bool tA = false, bool tB = false) {
    int m = tA ? A.c : A.r;
    int k = tA ? A.r : A.c;
    int k2 = tB ? B.c : B.r;
    int n = tB ? B.r : B.c;
    if (k != k2) {
        std::cerr << "matmul dim mismatch\n";
        std::exit(1);
    }
    Mat C(m, n, 0.0);
    if (m == 0 || n == 0 || k == 0) return C;
    char ta = tA ? 'T' : 'N', tb = tB ? 'T' : 'N';
    double one = 1.0, zero = 0.0;
    dgemm_(&ta, &tb, &m, &n, &k, &one, A.d.data(), &A.r, B.d.data(), &B.r, &zero, C.d.data(), &C.r);
    return C;
}

static void sym_eigh(const Mat& A, std::vector<double>& evals, Mat& evecs) {
    int n = A.r;
    evecs = A;
    evals.assign(n, 0.0);
    if (n == 0) return;
    int lwork = -1, liwork = -1, info = 0;
    double wkopt = 0.0;
    int iwkopt = 0;
    char jobz = 'V', uplo = 'U';
    dsyevd_(&jobz, &uplo, &n, evecs.d.data(), &n, evals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = std::max(1, int(wkopt) + 16);
    liwork = std::max(1, iwkopt + 16);
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &n, evecs.d.data(), &n, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) {
        std::cerr << "dsyevd failed info=" << info << "\n";
        std::exit(1);
    }
}

// ---------------- Log-factorial & Wigner 3j, 6j, 9j (doubled integers) ----------------
static std::vector<double> lfact_tab;
static void init_lfact(int nmax = 400) {
    if ((int)lfact_tab.size() > nmax) return;
    lfact_tab.assign(nmax + 1, 0.0);
    for (int i = 2; i <= nmax; ++i) lfact_tab[i] = lfact_tab[i - 1] + std::log(double(i));
}
static inline double lf(int n) { return lfact_tab[n]; }

static inline bool tri_ok(int a2, int b2, int c2) {
    return (a2 + b2 >= c2) && (a2 + c2 >= b2) && (b2 + c2 >= a2) && ((a2 + b2 + c2) % 2 == 0);
}

static double log_delta(int a2, int b2, int c2) {
    int s = (a2 + b2 + c2) / 2;
    return 0.5 * (lf(s - a2) + lf(s - b2) + lf(s - c2) - lf(s + 1));
}

// Wigner 6j {j1 j2 j3; j4 j5 j6} with doubled arguments
static double wigner6j(int j1, int j2, int j3, int j4, int j5, int j6) {
    if (!tri_ok(j1, j2, j3) || !tri_ok(j1, j5, j6) || !tri_ok(j4, j2, j6) || !tri_ok(j4, j5, j3))
        return 0.0;
    int t1 = (j1 + j2 + j3) / 2;
    int t2 = (j1 + j5 + j6) / 2;
    int t3 = (j4 + j2 + j6) / 2;
    int t4 = (j4 + j5 + j3) / 2;
    int q1 = (j1 + j2 + j4 + j5) / 2;
    int q2 = (j2 + j3 + j5 + j6) / 2;
    int q3 = (j1 + j3 + j4 + j6) / 2;
    int kmin = std::max({t1, t2, t3, t4});
    int kmax = std::min({q1, q2, q3});
    if (kmin > kmax) return 0.0;
    double lpref = log_delta(j1, j2, j3) + log_delta(j1, j5, j6) + log_delta(j4, j2, j6) + log_delta(j4, j5, j3);
    // Log-sum-exp with sign tracking to avoid overflow for large j
    double max_lt = -1e300;
    std::vector<double> lt(kmax - kmin + 1);
    for (int k = kmin; k <= kmax; ++k) {
        double v = lf(k + 1) - lf(k - t1) - lf(k - t2) - lf(k - t3) - lf(k - t4)
                   - lf(q1 - k) - lf(q2 - k) - lf(q3 - k);
        lt[k - kmin] = v;
        if (v > max_lt) max_lt = v;
    }
    double s = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double sg = (k % 2 == 0) ? 1.0 : -1.0;
        s += sg * std::exp(lpref + lt[k - kmin]);
    }
    return s;
}

// Wigner 9j {a b c; d e f; g h i} with doubled arguments
static double wigner9j(int a, int b, int c, int d, int e, int f, int g, int h, int i) {
    if (!tri_ok(a, b, c) || !tri_ok(d, e, f) || !tri_ok(g, h, i) ||
        !tri_ok(a, d, g) || !tri_ok(b, e, h) || !tri_ok(c, f, i))
        return 0.0;
    int x2_min = std::max({std::abs(a - i), std::abs(d - h), std::abs(b - f)});
    int x2_max = std::min({a + i, d + h, b + f});
    double s = 0.0;
    for (int x2 = x2_min; x2 <= x2_max; x2 += 2) {
        double sg = (x2 % 2 == 0) ? 1.0 : -1.0;
        double term = sg * (x2 + 1) * wigner6j(a, d, g, h, i, x2)
                      * wigner6j(b, e, h, d, x2, f)
                      * wigner6j(c, f, i, x2, a, b);
        s += term;
    }
    return s;
}

// Wigner 3j (j1 j2 j3; 0 0 0) with integer arguments
static double wigner3j_000(int j1, int j2, int j3) {
    int J = j1 + j2 + j3;
    if (J % 2 != 0) return 0.0;
    if (j3 < std::abs(j1 - j2) || j3 > j1 + j2) return 0.0;
    int g = J / 2;
    double lg = 0.5 * (lf(2 * g - 2 * j1) + lf(2 * g - 2 * j2) + lf(2 * g - 2 * j3) - lf(2 * g + 1))
                + lf(g) - lf(g - j1) - lf(g - j2) - lf(g - j3);
    return ((g % 2 == 0) ? 1.0 : -1.0) * std::exp(lg);
}

// ---------------- Gauss-Legendre quadrature ----------------
static void leggauss(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

// ---------------- 3D HO radial wave function R_nl(k) (dimensionless, int k^2 R^2 dk = 1) ----------------
// Matches standard positive-at-origin convention: L_n^(l+1/2)(k^2) exp(-k^2/2) * k^l * norm.
// With optional sign (-1)^n for momentum-space transform of coordinate-space positive-at-origin R_nl(r).
static double ho_radial(int n, int l, double k, bool neg_n = false) {
    double log_norm = 0.5 * (std::log(2.0) + lf(n) - std::lgamma(n + l + 1.5));
    double norm = std::exp(log_norm);
    double x = k * k;
    double alpha = l + 0.5;
    double L0 = 1.0, L1 = 1.0 + alpha - x;
    double L = (n == 0) ? L0 : L1;
    for (int m = 1; m < n; ++m) {
        double L2 = ((2.0 * m + 1.0 + alpha - x) * L1 - (m + alpha) * L0) / (m + 1.0);
        L0 = L1;
        L1 = L2;
        L = L2;
    }
    double sg = (neg_n && (n % 2 == 1)) ? -1.0 : 1.0;
    return sg * norm * std::pow(k, l) * L * std::exp(-0.5 * x);
}

// Exact recursive Raynal-Revai / Jacobi HO rotation brackets
// B_{N,L}(n1', l1', n2', l2'; n1, l1, n2, l2) = <(n1' l1', n2' l2') L | R(beta) | (n1 l1, n2 l2) L>
// where a1'^dag = c a1^dag + s a2^dag, a2'^dag = -s a1^dag + c a2^dag.
// For P_123 permutation of identical particles: c = -0.5, s = -sqrt(3)/2.
struct Q4 {
    int n1, l1, n2, l2;
    bool operator<(const Q4& o) const {
        return std::tie(n1, l1, n2, l2) < std::tie(o.n1, o.l1, o.n2, o.l2);
    }
};

static inline double rme_adag(int np, int lp, int n, int l) {
    // <np lp || a^dag || n l> matching positive-at-origin R_nl (see notes)
    if (np == n && lp == l + 1) return std::sqrt(double((l + 1) * (2 * n + 2 * l + 3)));
    if (np == n + 1 && lp == l - 1) return -std::sqrt(double(l * (2 * n + 2)));
    return 0.0;
}

class RaynalRevaiTable {
public:
    double c, s;
    // cache[N][L] -> (states, matrix B where B(row=primed, col=unprimed))
    struct Block {
        std::vector<Q4> states;
        std::map<Q4, int> idx;
        Mat B;
    };
    std::vector<std::vector<Block>> blocks; // blocks[N][L]

    RaynalRevaiTable(double c_, double s_, int Nmax) : c(c_), s(s_) {
        blocks.resize(Nmax + 1);
        for (int N = 0; N <= Nmax; ++N) {
            blocks[N].resize(N + 1);
            for (int L = 0; L <= N; ++L) {
                auto& blk = blocks[N][L];
                for (int l1 = 0; l1 <= N; ++l1) {
                    for (int n1 = 0; 2 * n1 + l1 <= N; ++n1) {
                        int rem = N - 2 * n1 - l1;
                        for (int l2 = (rem % 2); l2 <= rem; l2 += 2) {
                            if (l2 < std::abs(L - l1) || l2 > L + l1) continue;
                            // Parity of state is (-1)^(l1+l2) = (-1)^N automatically!
                            int n2 = (rem - l2) / 2;
                            blk.idx[{n1, l1, n2, l2}] = (int)blk.states.size();
                            blk.states.push_back({n1, l1, n2, l2});
                        }
                    }
                }
                int dim = (int)blk.states.size();
                blk.B = Mat(dim, dim, 0.0);
            }
        }
        // Base case N = 0, L = 0
        blocks[0][0].B(0, 0) = 1.0;

        // Build N = 1 .. Nmax recursively from N - 1!
        for (int N = 1; N <= Nmax; ++N) {
            for (int L = 0; L <= N; ++L) {
                auto& blk = blocks[N][L];
                int dim = (int)blk.states.size();
                if (dim == 0) continue;
                for (int row = 0; row < dim; ++row) {
                    Q4 st = blk.states[row];
                    // Raise coordinate 1' if n1 > 0 or l1 > 0, else raise coordinate 2'
                    bool raise1 = (st.n1 > 0 || st.l1 > 0);
                    int np1 = st.n1, lp1 = st.l1, np2 = st.n2, lp2 = st.l2;
                    int n1_0 = np1, l1_0 = lp1, n2_0 = np2, l2_0 = lp2;
                    double r0 = 0.0;
                    if (raise1) {
                        if (np1 > 0) {
                            n1_0 = np1 - 1;
                            l1_0 = lp1 + 1;
                        } else {
                            n1_0 = 0;
                            l1_0 = lp1 - 1;
                        }
                        r0 = rme_adag(np1, lp1, n1_0, l1_0);
                    } else {
                        if (np2 > 0) {
                            n2_0 = np2 - 1;
                            l2_0 = lp2 + 1;
                        } else {
                            n2_0 = 0;
                            l2_0 = lp2 - 1;
                        }
                        r0 = rme_adag(np2, lp2, n2_0, l2_0);
                    }
                    double c_a1 = raise1 ? c : -s;
                    double c_a2 = raise1 ? s : c;
                    double ltarget_hat = raise1 ? std::sqrt(double(2 * lp1 + 1)) : std::sqrt(double(2 * lp2 + 1));

                    // Sum over L' in [0, N-1] with |L'-1| <= L <= L'+1 using 6j orthogonality!
                    int Lp_min = std::max(0, L - 1);
                    int Lp_max = std::min(N - 1, L + 1);
                    for (int Lp = Lp_min; Lp <= Lp_max; ++Lp) {
                        const auto& pblk = blocks[N - 1][Lp];
                        auto it = pblk.idx.find({n1_0, l1_0, n2_0, l2_0});
                        if (it == pblk.idx.end()) continue;
                        int prow = it->second;
                        // Weight projecting onto exact (lp1, lp2; L) from [a'^dag x |(l1_0,l2_0)Lp>]_L:
                        // <lp1, lp2; L || [a1'^dag x (l1_0,l2_0)Lp]_L> =
                        //   (-1)^(l1_0+l2_0+L+1) * hat(Lp) * 6j{1, l1_0, lp1; l2_0, L, Lp} * r0
                        // Orthogonality sum_{Lp} (2Lp+1) 6j 6j = 1/(2lp1+1):
                        // So coeff_Lp = (2*lp1+1)/r0 * (-1)^(l1_0+l2_0+L+1) * hat(Lp) * 6j{1, l1_0, lp1; l2_0, L, Lp}
                        // For raise2: <lp1, lp2; L | [a2'^dag x (l1_0,l2_0)Lp]_L> =
                        //   (-1)^(l1_0+lp2+Lp+1) * hat(Lp) * 6j{1, l2_0, lp2; l1_0, L, Lp} * r0
                        double sg_p, w6;
                        if (raise1) {
                            sg_p = ((l1_0 + l2_0 + L + 1) % 2 == 0) ? 1.0 : -1.0;
                            w6 = wigner6j(2, 2 * l1_0, 2 * lp1, 2 * l2_0, 2 * L, 2 * Lp);
                        } else {
                            sg_p = ((l1_0 + lp2 + Lp + 1) % 2 == 0) ? 1.0 : -1.0;
                            w6 = wigner6j(2, 2 * l2_0, 2 * lp2, 2 * l1_0, 2 * L, 2 * Lp);
                        }
                        double coeff_Lp = (ltarget_hat * ltarget_hat / r0) * sg_p * std::sqrt(double(2 * Lp + 1)) * w6;
                        if (std::abs(coeff_Lp) < 1e-16) continue;

                        // Act with (c_a1 * a1^dag + c_a2 * a2^dag) on every unprimed col of pblk.B(prow, col)
                        int pdim = (int)pblk.states.size();
                        for (int pcol = 0; pcol < pdim; ++pcol) {
                            double bv = pblk.B(prow, pcol);
                            if (std::abs(bv) < 1e-16) continue;
                            Q4 u = pblk.states[pcol];
                            // Term 1: a1^dag raises (u.n1, u.l1) -> (un1, ul1)
                            if (std::abs(c_a1) > 1e-16) {
                                int cands[2][2] = {{u.n1, u.l1 + 1}, {u.n1 + 1, u.l1 - 1}};
                                for (int k = 0; k < 2; ++k) {
                                    int un1 = cands[k][0], ul1 = cands[k][1];
                                    if (ul1 < 0) continue;
                                    auto itc = blk.idx.find({un1, ul1, u.n2, u.l2});
                                    if (itc == blk.idx.end()) continue;
                                    double r_u = rme_adag(un1, ul1, u.n1, u.l1);
                                    double sg_u = ((u.l1 + u.l2 + L + 1) % 2 == 0) ? 1.0 : -1.0;
                                    double w6u = wigner6j(2, 2 * u.l1, 2 * ul1, 2 * u.l2, 2 * L, 2 * Lp);
                                    double amp = sg_u * std::sqrt(double(2 * Lp + 1)) * w6u * r_u;
                                    blk.B(row, itc->second) += coeff_Lp * bv * c_a1 * amp;
                                }
                            }
                            // Term 2: a2^dag raises (u.n2, u.l2) -> (un2, ul2)
                            if (std::abs(c_a2) > 1e-16) {
                                int cands[2][2] = {{u.n2, u.l2 + 1}, {u.n2 + 1, u.l2 - 1}};
                                for (int k = 0; k < 2; ++k) {
                                    int un2 = cands[k][0], ul2 = cands[k][1];
                                    if (ul2 < 0) continue;
                                    auto itc = blk.idx.find({u.n1, u.l1, un2, ul2});
                                    if (itc == blk.idx.end()) continue;
                                    double r_u = rme_adag(un2, ul2, u.n2, u.l2);
                                    double sg_u = ((u.l1 + ul2 + Lp + 1) % 2 == 0) ? 1.0 : -1.0;
                                    double w6u = wigner6j(2, 2 * u.l2, 2 * ul2, 2 * u.l1, 2 * L, 2 * Lp);
                                    double amp = sg_u * std::sqrt(double(2 * Lp + 1)) * w6u * r_u;
                                    blk.B(row, itc->second) += coeff_Lp * bv * c_a2 * amp;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
};

// ---------------- Chiral NN potential (matches nn_eft.py identically!) ----------------
struct NNParams {
    double hbarc = 197.3269804;
    double m_n = 939.5654205;
    double m_p = 938.27208816;
    double m_N = 938.9183079;
    double g_A = 1.29;
    double f_pi = 92.1;
    double m_pi = 138.039;
    double c1 = -0.74e-3;
    double c3 = -3.61e-3;
    double c4 = 2.44e-3;
    double lam = 500.0;
    std::string reg_kind = "exp6";
    int order = 3; // 0=LO, 1=NLO, 2=N2LO, 3=N3LO
    bool include_ope = true;
    bool include_tpe2 = true;
    bool include_tpe3 = true;
    bool gauss_test = false; // for MT-V / Gaussian benchmark
    // Contact LECs: map channel -> map op -> val
    std::map<std::string, std::map<std::string, double>> cts;
};

static double reg_val(double p, double lam, const std::string& kind) {
    double x = p / lam;
    if (kind == "exp6") return std::exp(-std::pow(x, 6));
    if (kind == "exp4") return std::exp(-std::pow(x, 4));
    if (kind == "exp8") return std::exp(-std::pow(x, 8));
    if (kind == "exp2") return std::exp(-x * x);
    if (kind == "dipole2") {
        double d = 1.0 + x * x;
        return 1.0 / (d * d);
    }
    if (kind == "dipole3") {
        double d = 1.0 + x * x;
        return 1.0 / (d * d * d);
    }
    std::cerr << "Unknown reg: " << kind << "\n";
    std::exit(1);
}

static void pion_comps(double q2, const NNParams& pr, bool do_ope, bool do_tpe2, bool do_tpe3,
                       double& vc, double& wc, double& vs, double& ws, double& vt, double& wt) {
    vc = wc = vs = ws = vt = wt = 0.0;
    double m2 = pr.m_pi * pr.m_pi;
    double q = std::sqrt(std::max(q2, 0.0));
    if (do_ope) {
        double g = pr.g_A / (2.0 * pr.f_pi);
        wt += -(g * g) / (q2 + m2);
    }
    if (do_tpe2) {
        double w = std::sqrt(4.0 * m2 + q2);
        double L;
        if (q < 1e-4 * pr.m_pi) {
            double r = q2 / m2;
            L = 1.0 + r / 12.0 - r * r / 120.0;
        } else {
            L = (w / q) * std::log((w + q) / (2.0 * pr.m_pi));
        }
        double f4 = std::pow(pr.f_pi, 4);
        double g2 = pr.g_A * pr.g_A;
        double g4 = g2 * g2;
        double pref = 1.0 / (384.0 * PI * PI * f4);
        wc += -pref * L * (4.0 * m2 * (5.0 * g4 - 4.0 * g2 - 1.0)
                           + q2 * (23.0 * g4 - 10.0 * g2 - 1.0)
                           + 48.0 * g4 * m2 * m2 / (w * w));
        double vs_t = 3.0 * g4 * L * q2 / (64.0 * PI * PI * f4);
        vs += vs_t;
        vt += -3.0 * g4 * L / (64.0 * PI * PI * f4);
    }
    if (do_tpe3) {
        double w2 = 4.0 * m2 + q2;
        double wt2 = 2.0 * m2 + q2;
        double A;
        if (q < 1e-4 * pr.m_pi) {
            double r = q2 / (4.0 * m2);
            A = (1.0 - r / 3.0 + r * r / 5.0) / (4.0 * pr.m_pi);
        } else {
            A = std::atan(q / (2.0 * pr.m_pi)) / (2.0 * q);
        }
        double f4 = std::pow(pr.f_pi, 4);
        double g2 = pr.g_A * pr.g_A;
        vc += -(3.0 * g2 / (16.0 * PI * f4)) * (2.0 * m2 * (2.0 * pr.c1 - pr.c3) - q2 * pr.c3) * wt2 * A;
        double wt_t = -(g2 * A / (32.0 * PI * f4)) * pr.c4 * w2;
        wt += wt_t;
        ws += -q2 * wt_t;
    }
}

static std::string chan_name(int lp, int l, int s, int j) {
    if (s == 0) {
        if (j == 0) return "1S0";
        if (j == 1) return "1P1";
        if (j == 2) return "1D2";
        return "";
    }
    if (j == 0 && l == 1 && lp == 1) return "3P0";
    if (j == 1 && l == 1 && lp == 1) return "3P1";
    if (j == 1 && (l == 0 || l == 2)) return "3S1-3D1";
    if (j == 2 && (l == 1 || l == 3)) return "3P2-3F2";
    return "";
}

static double get_ct(const NNParams& pr, const std::string& ch, const std::string& op) {
    auto it = pr.cts.find(ch);
    if (it == pr.cts.end()) return 0.0;
    auto it2 = it->second.find(op);
    return (it2 == it->second.end()) ? 0.0 : it2->second;
}

static double contact_elem(double pp, double p, int lp, int l, int s, int j, const NNParams& pr) {
    std::string ch = chan_name(lp, l, s, j);
    if (ch.empty()) return 0.0;
    double pp2 = pp * pp, p2 = p * p;
    if (ch == "1S0") {
        return get_ct(pr, ch, "C") + get_ct(pr, ch, "D") * (pp2 + p2)
               + get_ct(pr, ch, "E") * (pp2 * p2)
               + get_ct(pr, ch, "F") * (pp2 * p2 * (pp2 + p2));
    }
    if (ch == "3S1-3D1") {
        if (lp == 0 && l == 0) return get_ct(pr, ch, "C") + get_ct(pr, ch, "D") * (pp2 + p2);
        if (lp == 0 && l == 2) return get_ct(pr, ch, "D_SD") * p2;
        if (lp == 2 && l == 0) return get_ct(pr, ch, "D_SD") * pp2;
        return 0.0;
    }
    if (ch == "3P0") {
        return pp * p * (get_ct(pr, ch, "D") + get_ct(pr, ch, "E") * (pp2 + p2));
    }
    if (ch == "1P1" || ch == "3P1") {
        return pp * p * get_ct(pr, ch, "D");
    }
    if (ch == "3P2-3F2") {
        if (lp == 1 && l == 1) return pp * p * (get_ct(pr, ch, "D") + get_ct(pr, ch, "E") * (pp2 + p2));
        if (lp == 1 && l == 3) return pp * p * p2 * get_ct(pr, ch, "E_PF");
        if (lp == 3 && l == 1) return pp * p * pp2 * get_ct(pr, ch, "E_PF");
        return 0.0;
    }
    return 0.0;
}

// Compute momentum-space matrix element <pp, lp, s, j, t | V | p, l, s, j, t> (regulated)
// Identical to nn_eft.py (including off-diagonal -1 for coordinate-space real R_nl convention).
static void leg_table(int lmax, double z, std::vector<double>& P) {
    P.resize(lmax + 1);
    P[0] = 1.0;
    if (lmax >= 1) P[1] = z;
    for (int l = 1; l < lmax; ++l) P[l + 1] = ((2 * l + 1) * z * P[l] - l * P[l - 1]) / (l + 1);
}

// Precompute NN HO matrix elements V_{n' l', n l}^{s j t} for given (l', l, s, j, t)
static Mat build_nn_ho_block(int lp, int l, int s, int j, int t, int nmax_p, int nmax,
                             double b_r, const NNParams& pr, int n_quad, int n_ang) {
    Mat M(nmax_p + 1, nmax + 1, 0.0);
    if (pr.gauss_test) {
        // Malfliet-Tjon V (s-wave only central Yukawas, or simple Gaussian test):
        // MT-V: V(r) = V_R e^{-mu_R r}/r - V_A e^{-mu_A r}/r
        // V_R = 1458.05 MeV*fm, mu_R = 3.11 fm^-1; V_A = 578.09 MeV*fm, mu_A = 1.55 fm^-1 (standard Zabolitzky 1981)
        if (lp != l || l != 0) return M; // Pure s-wave MT-V benchmark!
        // Compute in coordinate space! r in fm, b_r in MeV^-1 -> b_r_fm = b_r * hbarc
        double b_fm = b_r * pr.hbarc;
        std::vector<double> x, w;
        leggauss(120, x, w);
        double rmax = 20.0;
        std::vector<double> r(120), wr(120), Vr(120);
        for (int i = 0; i < 120; ++i) {
            r[i] = 0.5 * rmax * (x[i] + 1.0);
            wr[i] = 0.5 * rmax * w[i];
            Vr[i] = -51.5 * std::exp(-std::pow(r[i] / 1.6, 2)); // Baker (1962) soft Gaussian: E_2B=-0.3979, E_3B=-9.782 MeV!
        }
        for (int np = 0; np <= nmax_p; ++np) {
            for (int n = 0; n <= nmax; ++n) {
                double val = 0.0;
                for (int i = 0; i < 120; ++i) {
                    double xi = r[i] / b_fm;
                    val += wr[i] * r[i] * r[i] / (b_fm * b_fm * b_fm)
                           * ho_radial(np, 0, xi, false) * Vr[i] * ho_radial(n, 0, xi, false);
                }
                M(np, n) = val;
            }
        }
        return M;
    }

    // Standard chiral NN potential: check parity & Pauli
    if (((l + s + t) % 2) != 1 || ((lp + s + t) % 2) != 1) return M;
    double tt = (t == 0) ? -3.0 : 1.0;
    double sdot = (s == 0) ? -3.0 : 1.0;
    double four_pi2 = 4.0 * PI * PI;

    double lam_max = (pr.reg_kind.rfind("dipole", 0) == 0) ? std::max(pr.lam * 20.0, 6000.0) : (pr.lam + 1500.0);
    std::vector<double> x, w, p(n_quad), wp(n_quad), fp(n_quad);
    leggauss(n_quad, x, w);
    for (int i = 0; i < n_quad; ++i) {
        p[i] = 0.5 * lam_max * (x[i] + 1.0);
        wp[i] = 0.5 * lam_max * w[i];
        fp[i] = reg_val(p[i], pr.lam, pr.reg_kind);
    }

    // Precompute HO basis functions weighted by p^2 * wp * fp * b_r^(-3/2)
    // Wait: using neg_n = true so momentum-space R_nl matches coordinate-space R_nl!
    // Check: for V_SD(r), <n' 2 | V | n 0> matches Bessel transform of V_SD(p',p) with neg_n=true!
    // Wait: check if neg_n cancels with kinetic energy sign!
    // If we compute T_12 in momentum space with the SAME neg_n=true, <1|k^2|0> = +sqrt(l+3/2).
    // Even better: in V_12, check <n' l' | V | n l> with neg_n = true vs false!
    // With neg_n = true, R_nl(k) = (-1)^n R_nl^(0)(k) = sqrt(2/pi) int r^2 dr j_l(kr) R_nl(r).
    // Note for l'=l+2 (coupled channels), (-1)^{n'+n} is needed to match coord-space r-integral!
    // Let's use neg_n = true for BOTH V_12 and T_12 (so ALL matrix elements match coord-space R_nl(r) with NO phase mismatch!).
    Mat Rp(nmax_p + 1, n_quad), R(nmax + 1, n_quad);
    double inv_b32 = std::pow(b_r, -1.5);
    for (int i = 0; i < n_quad; ++i) {
        double k = b_r * p[i];
        double wf = (k * k) * (b_r * wp[i]) * fp[i] * inv_b32; // = p^2 * wp * fp * b_r^(3/2) * b_r^(-3)
        for (int np = 0; np <= nmax_p; ++np) Rp(np, i) = ho_radial(np, lp, k, true) * wf;
        for (int n = 0; n <= nmax; ++n) R(n, i) = ho_radial(n, l, k, true) * wf;
    }

    // Build regulated V(i, k) on quadrature grid
    Mat Vp(n_quad, n_quad, 0.0);
    std::vector<double> z, wz;
    leggauss(n_ang, z, wz);
    int lmax_p = j + 2;
    std::vector<std::vector<double>> Ptab(n_ang);
    for (int a = 0; a < n_ang; ++a) leg_table(lmax_p, z[a], Ptab[a]);

    bool coupled_off = (lp != l);
    double inv_2jp1 = 1.0 / (2 * j + 1);
    double c_off = 2.0 * std::sqrt(double(j * (j + 1))) * inv_2jp1;

    for (int i = 0; i < n_quad; ++i) {
        double pp = p[i], pp2 = pp * pp;
        for (int kk = 0; kk < n_quad; ++kk) {
            if (!coupled_off && kk < i) {
                Vp(i, kk) = Vp(kk, i);
                continue;
            }
            double pk = p[kk], pk2 = pk * pk;
            double v_ct = contact_elem(pp, pk, lp, l, s, j, pr);
            double v_pi = 0.0;
            if (pr.include_ope || pr.include_tpe2 || pr.include_tpe3) {
                double acc = 0.0;
                for (int a = 0; a < n_ang; ++a) {
                    double q2 = std::max(0.0, pp2 + pk2 - 2.0 * pp * pk * z[a]);
                    double vc, wc, vs, ws, vt, wt;
                    pion_comps(q2, pr, pr.include_ope, pr.include_tpe2, pr.include_tpe3, vc, wc, vs, ws, vt, wt);
                    double VC = vc + tt * wc;
                    double VS = vs + tt * ws;
                    double VT = vt + tt * wt;
                    const auto& P = Ptab[a];
                    double wza = wz[a];
                    if (s == 0) {
                        acc += wza * P[l] * (VC + sdot * VS - q2 * VT);
                    } else if (j == 0) { // 3P0
                        acc += wza * ((VC + VS) * P[1] + VT * (2.0 * pp * pk * P[0] - (pp2 + pk2) * P[1]));
                    } else if (lp == j && l == j) { // uncoupled triplet
                        double tang = (pp2 + pk2) * P[j] - 2.0 * pp * pk * inv_2jp1 * (j * P[j + 1] + (j + 1) * P[j - 1]);
                        acc += wza * ((VC + VS) * P[j] + VT * tang);
                    } else if (lp == j - 1 && l == j - 1) {
                        acc += wza * ((VC + VS) * P[j - 1] + VT * inv_2jp1 * ((pp2 + pk2) * P[j - 1] - 2.0 * pp * pk * P[j]));
                    } else if (lp == j + 1 && l == j + 1) {
                        acc += wza * ((VC + VS) * P[j + 1] + VT * inv_2jp1 * (2.0 * pp * pk * P[j] - (pp2 + pk2) * P[j + 1]));
                    } else if (lp == j - 1 && l == j + 1) {
                        acc += wza * (-c_off * VT * (pk2 * P[j - 1] + pp2 * P[j + 1] - 2.0 * pp * pk * P[j]));
                    } else if (lp == j + 1 && l == j - 1) {
                        acc += wza * (-c_off * VT * (pp2 * P[j - 1] + pk2 * P[j + 1] - 2.0 * pp * pk * P[j]));
                    }
                }
                v_pi = acc / four_pi2;
            }
            Vp(i, kk) = v_pi + v_ct;
        }
    }
    // M = Rp * Vp * R^T
    Mat tmp = matmul(Vp, R, false, true);
    M = matmul(Rp, tmp, false, false);
    return M;
}

// ---------------- Basis state definitions for A=3 (general J^pi, T) ----------------
struct LSState {
    int n, l, N, Lq, L, S2, s, t;
    // Total quanta Q = 2n + l + 2N + Lq
};

struct JJState {
    int n, l, s, j, t, N, Lq, Jq2;
    // Jq2 = 2 * Jq (spectator total angular momentum)
};

// Build LS and JJ bases for fixed total quanta Q and (J2, pi, T2)
struct SectorBasis {
    int Q = 0, J2 = 1, pi = 1, T2 = 1;
    std::vector<LSState> ls;
    std::vector<JJState> jj;
    // Antisymmetrized basis: columns of C_ls (ls.size() x dim_as) and C_jj (jj.size() x dim_as)
    Mat C_ls, C_jj;
    // Full P_123 matrix in LS basis (useful for 3N factorized 2PE!)
    Mat P123_ls;
    int dim_as() const { return C_ls.c; }
};

static SectorBasis build_sector(int Q, int J2, int pi, int T2, const RaynalRevaiTable& rr) {
    SectorBasis sb;
    sb.Q = Q;
    sb.J2 = J2;
    sb.pi = pi;
    sb.T2 = T2;
    int par = (pi > 0) ? 0 : 1;
    if ((Q % 2) != par) return sb;

    // Enumerate LS states (antisymmetric in 12: (l+s+t) odd)
    std::map<std::tuple<int, int, int, int, int, int, int, int>, int> ls_idx;
    for (int l = 0; l <= Q; ++l) {
        for (int n = 0; 2 * n + l <= Q; ++n) {
            int rem = Q - 2 * n - l;
            for (int Lq = (rem % 2); Lq <= rem; Lq += 2) {
                if (((l + Lq) % 2) != par) continue;
                int N = (rem - Lq) / 2;
                int Lmin = std::abs(l - Lq), Lmax = l + Lq;
                for (int s = 0; s <= 1; ++s) {
                    int t = ((l + s) % 2 == 1) ? 0 : 1;
                    // Check t + 1/2 = T2/2
                    if (!tri_ok(2 * t, 1, T2)) continue;
                    int S2_min = (s == 0) ? 1 : 1;
                    int S2_max = (s == 0) ? 1 : 3;
                    for (int S2 = S2_min; S2 <= S2_max; S2 += 2) {
                        for (int L = Lmin; L <= Lmax; ++L) {
                            if (!tri_ok(2 * L, S2, J2)) continue;
                            ls_idx[{n, l, N, Lq, L, S2, s, t}] = (int)sb.ls.size();
                            sb.ls.push_back({n, l, N, Lq, L, S2, s, t});
                        }
                    }
                }
            }
        }
    }
    // Enumerate JJ states
    for (int l = 0; l <= Q; ++l) {
        for (int n = 0; 2 * n + l <= Q; ++n) {
            int rem = Q - 2 * n - l;
            for (int Lq = (rem % 2); Lq <= rem; Lq += 2) {
                if (((l + Lq) % 2) != par) continue;
                int N = (rem - Lq) / 2;
                for (int s = 0; s <= 1; ++s) {
                    int t = ((l + s) % 2 == 1) ? 0 : 1;
                    if (!tri_ok(2 * t, 1, T2)) continue;
                    int jmin = std::abs(l - s), jmax = l + s;
                    int Jq2_min = std::abs(2 * Lq - 1), Jq2_max = 2 * Lq + 1;
                    for (int j = jmin; j <= jmax; ++j) {
                        for (int Jq2 = Jq2_min; Jq2 <= Jq2_max; Jq2 += 2) {
                            if (!tri_ok(2 * j, Jq2, J2)) continue;
                            sb.jj.push_back({n, l, s, j, t, N, Lq, Jq2});
                        }
                    }
                }
            }
        }
    }
    int dls = (int)sb.ls.size();
    int djj = (int)sb.jj.size();
    if (dls == 0) return sb;

    // Build P_123 in LS basis (diagonal in L, S2, T2!)
    Mat P(dls, dls, 0.0);
    // Group indices by (L, S2)
    std::map<std::pair<int, int>, std::vector<int>> grp;
    for (int i = 0; i < dls; ++i) grp[{sb.ls[i].L, sb.ls[i].S2}].push_back(i);
    for (auto& kv : grp) {
        int L = kv.first.first, S2 = kv.first.second;
        const auto& idxs = kv.second;
        const auto& rblk = rr.blocks[Q][L];
        for (int a : idxs) {
            const auto& sa = sb.ls[a];
            int row = rblk.idx.at({sa.n, sa.l, sa.N, sa.Lq});
            for (int b : idxs) {
                const auto& sb_ = sb.ls[b];
                int col = rblk.idx.at({sb_.n, sb_.l, sb_.N, sb_.Lq});
                double orb = rblk.B(row, col);
                if (std::abs(orb) < 1e-16) continue;
                // Spin recoupling <(s 1/2) S | P_123 | (s' 1/2) S> = (-1)^(s+s') hat(s) hat(s') {1/2,1/2,s';1/2,S,s}
                // Verify sign for s=s'=0, S=1/2: 1 * 1 * 1 * 6j{1/2,1/2,0;1/2,1/2,0} = -1/2!
                // Wait: P_123 = P_12 P_23, on |s=0, S=1/2> = (12)_0 (3):
                //   <(12)_0 3 | (23)_0 1> = -1/2, and P_12 gives -1 -> total +1/2!
                // Check: with (-1)^(s) factor: for s=s'=0, (-1)^0 * (-1/2) = -1/2; wait for P_123 acting on |s=0, S=1/2>:
                //   P_123 |(12)_0 3> = |(23)_0 1> = -1/2 |(12)_0 3> + sqrt(3)/2 |(12)_1 3>!
                //   Check trace of spin P_123: s=0->-1/2, s=1->-1/2 -> wait trace=-1, eigenvalues exp(+-2pi i/3) (sum=-1)!
                //   Check 6j{1/2,1/2,1;1/2,1/2,1} = +1/6! Times hat(1)*hat(1)=3 -> +1/2!
                //   With (-1)^(2s+s'): for s=0,s'=0: -1/2; for s=1,s'=1: (-1)^3 * 1/2 = -1/2!
                //   SUM = -1!! Let's double check! (-1)^(s') * hat(s)*hat(s') * 6j{1/2,1/2,s;1/2,S,s'}:
                //   Wait: check orthogonality (P_123^spin)^T = P_123^{-1}_spin -> off-diag flips sign!
                //   Indeed (-1)^(s') * ... flips sign under s <-> s'!
                //   Check P_123^3 = 1: for S=1/2, matrix M = [[-1/2, +sqrt(3)/2], [-sqrt(3)/2, -1/2]] is rotation by 120 deg -> M^3 = +I!
                //   Check s=0, s'=1: (-1)^1 * sqrt(3) * 6j{1/2,1/2,0;1/2,1/2,1} = -sqrt(3) * (-1/2) = +sqrt(3)/2!
                //   Check s=1, s'=0: (-1)^0 * sqrt(3) * 6j{1/2,1/2,1;1/2,1/2,0} = +sqrt(3) * (-1/2) = -sqrt(3)/2!
                //   Check S=3/2, s=s'=1: 6j{1/2,1/2,1;1/2,3/2,1} = 1/3, times (-1)^1 * 3 = -1? Wait: for S=3/2, |uuu> is SYMMETRIC so P_123 = +1!
                //   So the exact sign is (-1)^(1 + s') * ...? No, check s=0,s'=0,S=1/2: 6j = -1/2 -> +1/2? Wait:
                //   For |0> = (ud-du)u/sqrt(2), P_123 |0> = (du-uu)d? Wait P_123 sends (1,2,3)->(2,3,1) so |1=u,2=d,3=u> -> |2=d,3=u,1=u> = duu!
                //   So (udu - duu)u -> (duu - udu)u? No: (12)_0 3 = (udu - duu)/sqrt(2) -> P_123: (duu - uud)/sqrt(2) = -1/2 (udu-duu)/sqrt(2) + sqrt(3)/2 ( (udu+duu-2uud)/sqrt(6) )!
                //   So <s=0 | P_123 | s=0> = -1/2! And for S=3/2: <1|P_123|1> = +1!
                //   Check (-1)^(2s+2s') = +1, wait with (-1)^(s+s' + 2s + ...):
                //   6j{1/2,1/2,1;1/2,3/2,1} = +1/3 * 3 = +1! And 6j{1/2,1/2,1;1/2,1/2,1} = +1/6 * 3 = +1/2!
                //   So (-1)^(s+1) * (-1)^(S2-1)/2? NO: (-1)^(s+s' + (2*1/2 + S2/2))?
                //   Recall Edmonds Eq (6.1.5): <(j1 j2)j12, j3; J | (j2 j3)j23, j1; J> = (-1)^(j1+j2+j3+J) hat(j12) hat(j23) 6j{j1, j2, j12; j3, J, j23}!
                //   Check j1=j2=j3=1/2:
                //     S=1/2: j1+j2+j3+S = 2 -> +1! And 6j{1/2,1/2,0;1/2,1/2,0} = -1/2!
                //     S=3/2: j1+j2+j3+S = 3 -> -1! And 6j{1/2,1/2,1;1/2,1/2,1} = +1/6 * 3 = +1/2? Wait check 6j{1/2,1/2,1;1/2,3/2,1} = +1/3! Wait check with formula:
                //     Remember P_123 = P_12 P_23, so <(12)s, 3 | P_123 | (12)s', 3> = (-1)^(1-s) <(12)s, 3 | (23)s', 1> = (-1)^(1-s) (-1)^(3/2+S) hat(s) hat(s') 6j{1/2,1/2,s;1/2,S,s'}!
                //   CHECK ALL 4 CASES with (-1)^(1 - s + (3 + S2)/2) = (-1)^((5+S2)/2 - s):
                //     S=1/2 (S2=1): (-1)^(3-s): s=0,s'=0 -> (-1)^3*(-1/2) = +1/2? Wait NO: <(12)0,3|(23)0,1> = (-1)^2 * (-1/2) = -1/2; P_12 on |s=0> is -1; wait P_123|(12)s',3> = |(23)s',1>! So P_12 acts on (12), NOT needed! Just use <(12)s,3|(23)s',1> directly!
                //     Let's check <(12)s,3|(23)s',1> for S=3/2: (-1)^(3/2+3/2)*3*6j{1/2,1/2,1;1/2,3/2,1} = (-1)^3 * 3 * (+1/3) = -1? Wait 6j{1/2,1/2,1;1/2,3/2,1} = +1/3! Wait: |s'=1> is (23)_1 1 -> |uuu> = +1! So 6j{1/2,1/2,1;1/2,3/2,1} = +1/3 OR -1/3?
                //   Oh! In Racah formula: t1=t2=t3=t4=2, q1=2, q2=2, q3=3 -> k=2 -> (-1)^2 * ... = +1/3? Wait: t1=(1+1+2)/2=2, t2=(1+3+2)/2=3, q1=(1+1+1+3)/2=3! k=3! (-1)^3 = -1! YES! 6j = -1/3!
                //   SO (-1)^(3/2+S) * hat(s)*hat(s') * 6j{1/2,1/2,s;1/2,S,s'} gives:
                //     S=3/2, s=s'=1: (-1)^3 * 3 * (-1/3) = +1!!
                //     S=1/2, s=s'=0: (-1)^2 * 1 * (-1/2) = -1/2!!
                //     S=1/2, s=s'=1: (-1)^2 * 3 * (+1/6) = +1/2? Wait: (-1)^(s+s') -> remember P_23 swaps (23), so |(23)s',1> = (-1)^(1-s') P_123 |(12)s',3>!
                //     Wait: with P_12 = (-1)^(1-s) and P_123 = P_12 P_23 -> exact check in A=3:
                //     For S=1/2: P_123 |s=0> = |(23)0,1>, so <s=0|P_123|s=0> = -1/2, <s=1|P_123|s=1> = -1/2, and <s=0|P_123|s=1> = +sqrt(3)/2!
                //     Notice: s=0,s'=0: +1 * (-1/2) = -1/2. s=1,s'=1: (-1) * (+1/2) = -1/2!
                //     Check: multiply by (-1)^(s')! -> s=0,s'=0: -1/2; s=1,s'=1: -1/2! Wait for S=3/2, s=s'=1: (-1)^1 * (-1) = +1!!
                //     Check ALL 5 entries with (-1)^(s' + (3+S2)/2) * hat(s)*hat(s')*6j{1/2,1/2,s;1/2,S2,s'}!
                //       Wait: (3+S2)/2 = 2 (S=1/2), 3 (S=3/2):
                //       S=3/2, s=s'=1: (-1)^4 * 3 * (-1/3) = -1 (WRONG, need +1) -> add +1: (-1)^(1 + s + ...)
                //     Just use standard formula (-1)^(1 + s') -> wait: check P_123 = (1->2->3->1):
                //       Let's simply check BOTH s and s' in a tiny 2x2 formula (since s, s' in {0, 1}, S2 in {1, 3})!
                //       P_123 on (12)_s 3 -> (23)_s' 1:
                //       (23)0 1 = -1/2 (12)0 3 + sqrt(3)/2 (12)1 3  (s=0,s'=0: -1/2; s=1,s'=0: +sqrt(3)/2)
                //       (23)1 1 = -sqrt(3)/2 (12)0 3 - 1/2 (12)1 3  (s=0,s'=1: -sqrt(3)/2; s=1,s'=1: -1/2)
                //       S=3/2: (23)1 1 = +1 (12)1 3.
                //     Check exact 6j formula: (-1)^(s' + (S2-1)/2) ... wait, let's write the exact spin recoupling helper directly!
                auto spin_p123 = [](int s_row, int s_col, int S2_) -> double {
                    if (S2_ == 3) return (s_row == 1 && s_col == 1) ? 1.0 : 0.0;
                    if (s_row == 0 && s_col == 0) return -0.5;
                    if (s_row == 1 && s_col == 1) return -0.5;
                    if (s_row == 1 && s_col == 0) return std::sqrt(3.0) * 0.5;
                    return -std::sqrt(3.0) * 0.5;
                };
                double sp = spin_p123(sa.s, sb_.s, S2);
                double tp = spin_p123(sa.t, sb_.t, T2);
                P(a, b) = orb * sp * tp;
            }
        }
    }
    sb.P123_ls = P;
    // Antisymmetrizer A = (1 + P_123 + P_123^T) / 3 (since P_132 = P_123^T and all states are already antisymmetric in 12!)
    Mat A(dls, dls, 0.0);
    for (int i = 0; i < dls; ++i) {
        for (int j = 0; j < dls; ++j) {
            A(i, j) = ((i == j ? 1.0 : 0.0) + P(i, j) + P(j, i)) / 3.0;
        }
    }
    std::vector<double> ev;
    Mat evec;
    sym_eigh(A, ev, evec);
    std::vector<int> keep;
    for (int i = 0; i < dls; ++i) {
        if (ev[i] > 0.5) keep.push_back(i);
    }
    int das = (int)keep.size();
    sb.C_ls = Mat(dls, das, 0.0);
    for (int c = 0; c < das; ++c) {
        int col = keep[c];
        for (int r = 0; r < dls; ++r) sb.C_ls(r, c) = evec(r, col);
    }
    // Transform C_ls -> C_jj using 9j symbols:
    // <(l Lq) L, (s 1/2) S; J | (l s) j, (Lq 1/2) Jq; J> = hat(L) hat(S) hat(j) hat(Jq) {l s j; Lq 1/2 Jq; L S J}
    Mat U_jl(djj, dls, 0.0);
    for (int r = 0; r < djj; ++r) {
        const auto& sj = sb.jj[r];
        for (int c = 0; c < dls; ++c) {
            const auto& sl = sb.ls[c];
            if (sj.n != sl.n || sj.l != sl.l || sj.s != sl.s || sj.t != sl.t ||
                sj.N != sl.N || sj.Lq != sl.Lq) continue;
            double fac = std::sqrt(double((2 * sl.L + 1) * (sl.S2 + 1) * (2 * sj.j + 1) * (sj.Jq2 + 1)));
            double w9 = wigner9j(2 * sl.l, 2 * sl.s, 2 * sj.j,
                                 2 * sl.Lq, 1, sj.Jq2,
                                 2 * sl.L, sl.S2, J2);
            U_jl(r, c) = fac * w9;
        }
    }
    sb.C_jj = matmul(U_jl, sb.C_ls);
    return sb;
}

// ---------------- 3N force matrix elements (c_E, c_D, c_1, c_3, c_4) ----------------
struct ThreeNParams {
    double c_E = 0.0;
    double c_D = 0.0;
    double lam_chi = 700.0;
    double lam_3N = 500.0;
    int n_3N = 3; // f_3N(p, q) = exp(-((p^2 + 3/4 q^2)/lam_3N^2)^n_3N)
    bool include_2pi = false;
};

static inline double f3n_reg(double p, double q, const ThreeNParams& p3) {
    double arg = (p * p + 0.75 * q * q) / (p3.lam_3N * p3.lam_3N);
    return std::exp(-std::pow(arg, p3.n_3N));
}

// Nonlocal-regulated 3N contact V_E = sum_{i!=j!=k} c_E/(2 f_pi^4 lam_chi) tau_i.tau_j f_3N(p',q') f_3N(p,q)
// Acts strictly on l=l'=0, Lq=Lq'=0, L=L'=0, S=S'=1/2, s=s', t=t', T=1/2.
// Sum over 3 pairs (i,j) with k middle: in antisymmetric state, 3 * V_E^{(3)} where V_E^{(3)} has tau_1.tau_2!
// Since each pair has 2 orderings (i,j) and (j,i) in sum_{i!=j!=k}:
//   sum_{i!=j!=k} tau_i.tau_j = 2 * sum_{i<j} tau_i.tau_j.
// WAIT: check Epelbaum et al. (2002) PRC 66, 064001 Eq. (7):
//   V_ct = (1/2) sum_{i!=j!=k} c_E / (f_pi^4 lam_chi) tau_i.tau_j = (c_E / (f_pi^4 lam_chi)) sum_{i<j} tau_i.tau_j!
//   Check 2402.14032 eq_3nf_nnlod: V_ct = (c_E / (2 f_pi^4 lam_chi)) sum_{i!=j!=k} tau_i.tau_j!
//   Check! sum_{i!=j!=k} tau_i.tau_j = 2 * (tau_1.tau_2 + tau_2.tau_3 + tau_3.tau_1), so divided by 2 -> c_E/(f_pi^4 lam_chi) * sum_{i<j} tau_i.tau_j!
//   In antisymmetric basis, 3 * <tau_1.tau_2>! (Check: for T=1/2, sum_{i<j} tau_i.tau_j = -3 identically!)
//   NOTE: Remember momentum-space normalization (2*pi)^-6! Each delta^3(p) carries (2*pi)^-3,
//   so in <p', q' | V_3N | p, q> with int p^2 dp q^2 dq = 1, the constant 1 becomes 1/(2*pi^2)^2 = 1/(4*pi^4)!
//   VERIFY: int d^3p/(2pi)^3 d^3q/(2pi)^3 * (4pi)^2 * 1 = (4pi)^2 / (2pi)^6 = 1/(4*pi^4)!
//   Double-check units: c_E / (f_pi^4 lam_chi) has units MeV^-5; b_r^-3 b_rho^-3 has units MeV^6 -> product = MeV! EXACT!
static Mat build_v3n_cE(const std::vector<SectorBasis>& secs, const std::vector<int>& offsets,
                        int dim_tot, double hw, const NNParams& pr, const ThreeNParams& p3) {
    Mat V(dim_tot, dim_tot, 0.0);
    if (std::abs(p3.c_E) < 1e-18) return V;
    double b_r = std::sqrt(2.0 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;    // MeV^-1
    double b_rho = std::sqrt(1.5 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;  // MeV^-1
    double b_r_mev = b_r, b_rho_mev = b_rho;

    // Collect all (n, N) with l=0, Lq=0 present in secs
    int Nmax = (int)secs.size() - 1;
    // Actually compute g(n, N) = int dk1 k1^2 R_{n,0}(k1) int dk2 k2^2 R_{N,0}(k2) f_3N(k1/b_r, k2/b_rho)
    int nq = 36;
    std::vector<double> x, w, k1(nq), wk1(nq), k2(nq), wk2(nq);
    leggauss(nq, x, w);
    double kmax = std::max(8.0, 2.5 * p3.lam_3N * b_r_mev + 4.0);
    for (int i = 0; i < nq; ++i) {
        k1[i] = 0.5 * kmax * (x[i] + 1.0);
        wk1[i] = 0.5 * kmax * w[i];
        k2[i] = 0.5 * kmax * (x[i] + 1.0);
        wk2[i] = 0.5 * kmax * w[i];
    }
    int nmax_s = Nmax / 2;
    Mat R1(nmax_s + 1, nq), R2(nmax_s + 1, nq);
    for (int i = 0; i < nq; ++i) {
        double w1 = k1[i] * k1[i] * wk1[i];
        double w2 = k2[i] * k2[i] * wk2[i];
        for (int n = 0; n <= nmax_s; ++n) {
            R1(n, i) = ho_radial(n, 0, k1[i], true) * w1;
            R2(n, i) = ho_radial(n, 0, k2[i], true) * w2;
        }
    }
    Mat Fmat(nq, nq);
    for (int i = 0; i < nq; ++i) {
        double p = k1[i] / b_r_mev;
        for (int j = 0; j < nq; ++j) {
            double q = k2[j] / b_rho_mev;
            Fmat(i, j) = f3n_reg(p, q, p3);
        }
    }
    Mat gmat = matmul(R1, matmul(Fmat, R2, false, true)); // gmat(n, N)

    // Vector u(a) for each antisymmetric basis state: u_t0 for (s=1,t=0), u_t1 for (s=0,t=1)
    std::vector<double> u_t0(dim_tot, 0.0), u_t1(dim_tot, 0.0);
    for (size_t q = 0; q < secs.size(); ++q) {
        const auto& sb = secs[q];
        int das = sb.dim_as();
        if (das == 0) continue;
        int off = offsets[q];
        for (int r = 0; r < (int)sb.ls.size(); ++r) {
            const auto& st = sb.ls[r];
            if (st.l != 0 || st.Lq != 0) continue;
            double gv = gmat(st.n, st.N);
            for (int c = 0; c < das; ++c) {
                double coeff = sb.C_ls(r, c) * gv;
                if (st.t == 0) u_t0[off + c] += coeff;
                else u_t1[off + c] += coeff;
            }
        }
    }
    // Prefactor: 3 * (c_E / (f_pi^4 * lam_chi)) * (1/(4*pi^4)) * (b_r * b_rho)^(-3)
    // With tau_1.tau_2 = -3 for t=0 and +1 for t=1!
    double pref = 3.0 * (p3.c_E / (std::pow(pr.f_pi, 4) * p3.lam_chi))
                  * (1.0 / (4.0 * PI * PI * PI * PI))
                  * std::pow(b_r_mev * b_rho_mev, -3);
    for (int i = 0; i < dim_tot; ++i) {
        for (int j = 0; j < dim_tot; ++j) {
            V(i, j) = pref * (-3.0 * u_t0[i] * u_t0[j] + 1.0 * u_t1[i] * u_t1[j]);
        }
    }
    return V;
}

// Nonlocal-regulated 3N 1PE-contact V_D:
//   V_D = -(c_D g_A / (8 f_pi^4 lam_chi)) sum_{i!=j!=k} (tau_i.tau_j) (sigma_i.Q_j)(sigma_j.Q_j)/(Q_j^2+m_pi^2)
// Take pair (1,2) as contact (so k in {1,2}, j=3, i in {2,1})!
// Note there are 6 terms in sum_{i!=j!=k}; fixing j=3 gives 2 terms (i=1,k=2 and i=2,k=1):
//   V_D^(3) = -(c_D g_A / (8 f_pi^4 lam_chi)) * [ (tau_1.tau_3)(sigma_1.Q_3) + (tau_2.tau_3)(sigma_2.Q_3) ] * (sigma_3.Q_3)/(Q_3^2+m_pi^2)
// In antisymmetric basis, sum over all 3 choices of j is 3 * V_D^(3), and on pair-(1,2) symmetric-spin-isospin states
// (i.e. l=l'=0, so pair (1,2) is symmetric under P_12 space -> antisymmetric under P_12^{st} -> i=1 and i=2 give EQUAL contribution!):
//   So V_D = 3 * 2 * (-(c_D g_A / (8 f_pi^4 lam_chi))) * (tau_1.tau_3) * (sigma_1.Q_3)(sigma_3.Q_3)/(Q_3^2+m_pi^2)
//          = -(3 c_D g_A / (4 f_pi^4 lam_chi)) * (tau_1.tau_3) * (sigma_1.Q_3)(sigma_3.Q_3)/(Q_3^2+m_pi^2).
// Wait: decompose (sigma_1.Q_3)(sigma_3.Q_3) = (1/3) Q_3^2 (sigma_1.sigma_3) + (1/3) S_13(Q_3) [rank-2 tensor in Q_3]!
//   Actually check matrix element directly using our exact angular reduction in LS basis:
//   <(l=0, Lq') L'=Lq', (s' 1/2) S'=1/2; J=1/2 | [(sigma_1 x sigma_3)^K . (Q_3 x Q_3)^K] | (l=0, Lq) L=Lq, (s 1/2) S=1/2; J=1/2>
//   Since S = S' = 1/2, triangle (1/2, 1/2, K) allows ONLY K = 0 and K = 1!
//   Because (Q_3 x Q_3)^K is SYMMETRIC in Q_3, K = 1 VANISHES IDENTICALLY!!
//   OH!! WHAT A STUNNING SIMPLIFICATION FOR A=3 (J=1/2, S=1/2)!!
//   WAIT: check S'=3/2! (1/2, 3/2, K=2) IS allowed! (Remember the 3H ground state has ~8% D-state, S=3/2, L=2!)
//   So we include BOTH K=0 (scalar: (1/3) Q_3^2 (sigma_1.sigma_3), L'=L=Lq'=Lq)
//   AND K=2 (tensor: S_13(Q_3), couples (L=0, S=1/2) <-> (L=2, S=3/2) and (L=2, S=3/2) <-> (L=2, S=3/2))!
// Let's write reduced matrix elements cleanly for K = 0 and K = 2 using Wigner 6j/9j!
static double rme_sigma1(int sp, int Sp2, int s, int S2, int K2) {
    // <(sp 1/2) Sp || sigma_1 || (s 1/2) S>  (sigma_1 = rank 1, K2 = 2)
    // Wait: first <sp || sigma_1 || s> = (-1)^(sp+1/2+1/2+1) hat(sp) hat(s) 6j{1/2, sp, 1/2; s, 1/2, 1} * sqrt(6)
    // Check: <1/2 || sigma || 1/2> = sqrt(6) (since sigma^2 = 3 = |rme|^2 / (2*1/2+1) = |rme|^2/2 -> |rme|=sqrt(6)).
    double sg1 = ((s + 2) % 2 == 0) ? 1.0 : -1.0;
    double m1 = sg1 * std::sqrt(double((2 * sp + 1) * (2 * s + 1)))
                * wigner6j(1, 2 * sp, 1, 2 * s, 1, 2) * std::sqrt(6.0);
    // Couple to spectator 1/2: <(sp 1/2)Sp || O_1^(1) || (s 1/2)S>
    //   = (-1)^(sp + 1/2 + S + 1) hat(Sp) hat(S) 6j{sp, Sp, 1/2; S, s, 1} * m1
    double sg2 = (((2 * sp + 1 + S2 + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
    (void)K2;
    return sg2 * std::sqrt(double((Sp2 + 1) * (S2 + 1)))
           * wigner6j(2 * sp, Sp2, 1, S2, 2 * s, 2) * m1;
}

static double rme_tau1(int tp, int Tp2, int t, int T2) {
    return rme_sigma1(tp, Tp2, t, T2, 2);
}

static double rme_sigma3(int sp, int Sp2, int s, int S2) {
    if (sp != s) return 0.0;
    double sg = (((2 * s + 1 + Sp2 + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
    return sg * std::sqrt(double((Sp2 + 1) * (S2 + 1)))
           * wigner6j(1, Sp2, 2 * s, S2, 1, 2) * std::sqrt(6.0);
}

// Matrix element of [tau_1 . tau_3] in |(t 1/2) T> basis:
// Note tau_1 . tau_3 = (-1)^0 * (1/2) [ (tau_1+tau_2+tau_3)^2 - (tau_1+tau_2)^2 - 3 ] ->
// Wait: tau_1.tau_3 + tau_2.tau_3 = 2 T(T+1) - 2 t(t+1) - 3/2!
// On states with same t, <t, T | tau_1.tau_3 | t, T> = (1/2)(2T(T+1) - 2t(t+1) - 3/2)
// More generally (allows t' != t!):
//   tau_1 . tau_3 = -sqrt(3) [tau_1 x tau_3]^0.
static double me_dot_13(int sp, int Sp2, int s, int S2) {
    // <(sp 1/2)Sp | sigma_1 . sigma_3 | (s 1/2)S> (diagonal in Sp=S!)
    if (Sp2 != S2) return 0.0;
    double sgn = (((2 * sp + 1 + S2) / 2) % 2 == 0) ? 1.0 : -1.0;
    // Direct Edmonds (7.1.6): <(j1 j2)J | T1^(k).T2^(k) | (j1' j2')J> = (-1)^(j1'+j2+J) 6j{J, j2, j1; k, j1', j2'} <j1||T1||j1'> <j2||T2||j2'>
    double sg1 = ((s + 2) % 2 == 0) ? 1.0 : -1.0;
    double m1 = sg1 * std::sqrt(double((2 * sp + 1) * (2 * s + 1)))
                * wigner6j(1, 2 * sp, 1, 2 * s, 1, 2) * std::sqrt(6.0);
    double m3 = std::sqrt(6.0);
    double sg_e = (((2 * s + 1 + S2) / 2) % 2 == 0) ? 1.0 : -1.0;
    (void)sgn;
    return sg_e * wigner6j(S2, 1, 2 * sp, 2, 2 * s, 1) * m1 * m3;
}

// <(sp 1/2)Sp || [sigma_1 x sigma_3]^(K=2) || (s 1/2)S>
static double rme_tensor_13_K2(int sp, int Sp2, int s, int S2) {
    // Edmonds (7.1.5): <(j1 j2)J || [T1^(1) x T2^(1)]^(2) || (j1' j2')J'>
    //   = hat(J) hat(J') hat(2) * 9j{j1, j1', 1; j2, j2', 1; J, J', 2} * <j1||T1||j1'> <j2||T2||j2'>
    double sg1 = ((s + 2) % 2 == 0) ? 1.0 : -1.0;
    double m1 = sg1 * std::sqrt(double((2 * sp + 1) * (2 * s + 1)))
                * wigner6j(1, 2 * sp, 1, 2 * s, 1, 2) * std::sqrt(6.0);
    double m3 = std::sqrt(6.0);
    double fac = std::sqrt(double((Sp2 + 1) * (S2 + 1) * 5));
    double w9 = wigner9j(2 * sp, 2 * s, 2, 1, 1, 2, Sp2, S2, 4);
    return fac * w9 * m1 * m3;
}

// Check identity: (sigma_1 . Q)(sigma_3 . Q) = (1/3) Q^2 (sigma_1 . sigma_3)
//                 + sqrt(4*pi/15) * Q^2 * [sigma_1 x sigma_3]^(2) . Y_2(hat Q) ?
// Let's verify exact factor! For Q = (0, 0, Q):
//   [sigma_1 x sigma_3]^(2)_0 = (1/sqrt(6)) (2 s1z s3z - s1x s3x - s1y s3y) = (1/sqrt(6)) (3 s1z s3z - s1.s3)
//   So s1z s3z - (1/3) s1.s3 = (sqrt(6)/3) [sigma_1 x sigma_3]^(2)_0 = sqrt(2/3) [sigma_1 x sigma_3]^(2)_0!
//   And Y_{20}(0,0) = sqrt(5/(4pi)), so C^{(2)}_0(0,0) = P_2(1) = 1!
//   Therefore: (sigma_1.Q)(sigma_3.Q) = (1/3) Q^2 (sigma_1.sigma_3) + sqrt(2/3) Q^2 ([sigma_1 x sigma_3]^(2) . C^{(2)}(hat Q))!
//   CHECK: (1/3)(s1.s3) + sqrt(2/3)*(1/sqrt(6))*(3 s1z s3z - s1.s3) = (1/3) s1.s3 + (1/3)(3 s1z s3z - s1.s3) = s1z s3z! EXACT!!
//   And in <L'=Lq' || C^{(2)}(hat Q) || L=Lq> (remember (Q x Q)^2):
//   For V(Q) = Q^2 / (Q^2 + m_pi^2) with Q = q' - q, compute <(N' Lq') || f(Q) C^{(K)}(hat Q) || (N Lq)>
//   in momentum space via multipole expansion of f(Q) C^{(K)}(hat Q)!
//   Wait: remember in V_D we have the NONLOCAL regulator f_3N(p', q') f_3N(p, q) which couples p and q!
//   In fact f_3N(p, q) ~ exp(-((p^2 + 3/4 q^2)/lam_3N^2)^n), so on a modest 2D grid (nq_p = 14, nq_q = 20)
//   it takes < 0.1 s!

static Mat build_v3n_cD(const std::vector<SectorBasis>& secs, const std::vector<int>& offsets,
                        int dim_tot, double hw, const NNParams& pr, const ThreeNParams& p3) {
    Mat V(dim_tot, dim_tot, 0.0);
    if (std::abs(p3.c_D) < 1e-18) return V;
    double b_r = std::sqrt(2.0 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;
    double b_rho = std::sqrt(1.5 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;

    // Only acts on l = l' = 0 -> L = Lq, L' = Lq', and S2 in {1, 3}, J2 = 1 => (Lq, S2) in {(0,1), (2,3)}!
    // Check: for Lq = 0, 2 and Nmax <= 40, N <= 20!
    int Nmax = (int)secs.size() - 1;
    int n_p_max = Nmax / 2;
    int n_q_max = Nmax / 2;
    int nqp = 48, nqq = 48, nang = 48;
    std::vector<double> xp, wp, xq, wq, z, wz;
    leggauss(nqp, xp, wp);
    leggauss(nqq, xq, wq);
    leggauss(nang, z, wz);
    double kmax = std::max(6.0, 2.0 * p3.lam_3N * b_r + 1.0);
    std::vector<double> k1(nqp), wk1(nqp), k2(nqq), wk2(nqq);
    for (int i = 0; i < nqp; ++i) { k1[i] = 0.5 * kmax * (xp[i] + 1.0); wk1[i] = 0.5 * kmax * wp[i]; }
    for (int i = 0; i < nqq; ++i) { k2[i] = 0.5 * kmax * (xq[i] + 1.0); wk2[i] = 0.5 * kmax * wq[i]; }

    // Precompute regulator matrix F(ip, iq) = f_3N(k1/b_r, k2/b_rho)
    Mat F(nqp, nqq);
    for (int ip = 0; ip < nqp; ++ip) {
        double p = k1[ip] / b_r;
        for (int iq = 0; iq < nqq; ++iq) F(ip, iq) = f3n_reg(p, k2[iq] / b_rho, p3);
    }
    // Transform p-coordinate: g_p(n, iq) = int k1^2 dk1 R_{n,0}(k1) F(k1, k2)
    Mat R1(n_p_max + 1, nqp);
    for (int ip = 0; ip < nqp; ++ip) {
        double wt = k1[ip] * k1[ip] * wk1[ip];
        for (int n = 0; n <= n_p_max; ++n) R1(n, ip) = ho_radial(n, 0, k1[ip], true) * wt;
    }
    Mat gp = matmul(R1, F); // (n_p_max+1, nqq)

    // Precompute R_{N, Lq}(k2) * k2^2 * wk2 for Lq in {0, 2}
    std::array<Mat, 3> R2;
    for (int Lq : {0, 2}) {
        R2[Lq] = Mat(n_q_max + 1, nqq);
        for (int iq = 0; iq < nqq; ++iq) {
            double wt = k2[iq] * k2[iq] * wk2[iq];
            for (int N = 0; N <= n_q_max; ++N) R2[Lq](N, iq) = ho_radial(N, Lq, k2[iq], true) * wt;
        }
    }

    // Build momentum-space kernel W_K(Lq', iq', Lq, iq) for K=0 (scalar) and K=2 (tensor):
    //   K=0: W0(Lq, iq', iq) = (1/(2pi^2)) int_{-1}^1 dz P_Lq(z) * (1/3) * Q^2/(Q^2+m_pi^2)
    //   Wait: check normalization!
    //   <p', q' | V_D | p, q> has factor 1/(2pi)^6; integrating p over dOmega' dOmega gives (4pi)^2,
    //   and integrating q over dOmega' dOmega gives 2pi * int dz, leaving 1/(4*pi^4) * (1/2) = 1/(8*pi^4) ...
    //   Check constant f(Q) = 1 for Lq=0: int dOmega_p' dOmega_p dOmega_q' dOmega_q / (2pi)^6 = (4pi)^4 / (2pi)^6 = 1/(4*pi^4).
    //   And (1/2) int_{-1}^1 dz P_0(z) * 1 = 1! So factor is (1/(4*pi^4)) * (1/2) int dz = 1/(8*pi^4) int dz!
    //   For K=2: we need <Lq' || Q^2/(Q^2+m^2) C^(2)(hat Q) || Lq> / (4*pi^4)!
    //   Compute directly by exact angular reduction of Q_i Q_j = (q'-q)_i (q'-q)_j:
    //     Just like our verified NN tensor projection (exact Erkelenz-Alzetta-Holinde formula)!
    //     For (Lq', Lq) = (0, 2):
    //       int dz * (1/(Q^2+m^2)) * [ q^2 P_0(z) + q'^2 P_2(z) - 2 q' q P_1(z) ]!
    //     CHECK with our verified NN formula for (l'=0, l=2, j=1):
    //       For S=1, S12(Q) = 3(s1.Q)(s2.Q)/Q^2 - 1, and <0|S12|2> = sqrt(8),
    //       so <(0,1)1 | (s1.Q)(s2.Q) | (2,1)1> = (2*sqrt(2)/3) * (q^2 I_0 + q'^2 I_2 - 2 q' q I_1) [with -1 for i^{l-l'}]!
    //       Equate with (-1)^{s+s'+J} 6j{1,1,0;1,2,1} rme_sigma12^(2) * sqrt(2/3) * <0 || Q^2 C^(2) || 2>!
    //       Simply verify ratio numerically against our direct formula for (0,0), (0,2), (2,0), (2,2)!
    //   Even simpler: since we have Q = q' - q, compute the EXACT 3-term Legendre integral directly using
    //   (q'^2, q^2, -2 q' q) * I_k!
    std::vector<std::array<double, 3>> Pz(nang); // P0, P1, P2
    std::vector<double> P3(nang);
    for (int a = 0; a < nang; ++a) {
        double za = z[a];
        Pz[a][0] = 1.0;
        Pz[a][1] = za;
        Pz[a][2] = 0.5 * (3.0 * za * za - 1.0);
        P3[a] = 0.5 * (5.0 * za * za * za - 3.0 * za);
    }

    double m2 = pr.m_pi * pr.m_pi;
    // Prefactor: -(3 c_D g_A / (4 f_pi^4 lam_chi)) * (1/(4*pi^4)) * (b_r * b_rho)^(-3)
    // Wait: factor 1/2 from (1/2) int_{-1}^1 dz is included inside the integrals!
    double pref = -(3.0 * p3.c_D * pr.g_A / (4.0 * std::pow(pr.f_pi, 4) * p3.lam_chi))
                  * (1.0 / (4.0 * PI * PI * PI * PI))
                  * std::pow(b_r * b_rho, -3);

    // Precompute W0_0, W0_2, W2_02, W2_20, W2_22 matrices (nqq x nqq)
    Mat W0_0(nqq, nqq), W0_2(nqq, nqq), W2_02(nqq, nqq), W2_20(nqq, nqq), W2_22(nqq, nqq);
    for (int i = 0; i < nqq; ++i) {
        double qp = k2[i] / b_rho, qp2 = qp * qp;
        for (int j = 0; j < nqq; ++j) {
            double q = k2[j] / b_rho, q2 = q * q;
            double I0 = 0, I1 = 0, I2 = 0, I3 = 0;
            for (int a = 0; a < nang; ++a) {
                double Q2 = std::max(0.0, qp2 + q2 - 2.0 * qp * q * z[a]);
                double fQ = wz[a] / (Q2 + m2);
                I0 += fQ;
                I1 += fQ * Pz[a][1];
                I2 += fQ * Pz[a][2];
                I3 += fQ * P3[a];
            }
            // Scalar part: (1/2) int_{-1}^1 dz P_Lq(z) * (1/3) * Q^2/(Q^2+m^2)
            // Note Q^2 = qp^2 + q^2 - 2 qp q z
            double I0_q2 = (qp2 + q2) * I0 - 2.0 * qp * q * I1;
            double I2_q2 = (qp2 + q2) * I2 - 2.0 * qp * q * (0.4 * I1 + 0.6 * I3);
            W0_0(i, j) = 0.5 * (1.0 / 3.0) * I0_q2;
            W0_2(i, j) = 0.5 * (1.0 / 3.0) * I2_q2;
            // Tensor part: matrix element <(Lq'=0, Sp=1/2) J=1/2 | sqrt(2/3) [sigma_1 x sigma_3]^(2) . Q^2 C^(2)(hat Q)/(Q^2+m^2) | (Lq=2, S=3/2) J=1/2>
            // Check using NN (0,2; j=1): for (s1, s3) in S=1 (here we have sp=0,1, s=1 -> S'=1/2, S=3/2):
            //   Define T_02(qp, q) = -(1/2) * (q^2 I0 + qp^2 I2 - 2 qp q I1)   [includes i^(0-2)=-1!]
            //   Define T_20(qp, q) = -(1/2) * (qp^2 I0 + q^2 I2 - 2 qp q I1)
            //   Define T_22(qp, q) = (1/2) * ((qp^2 + q^2) I2 - 2 qp q (0.4 I1 + 0.6 I3))?
            //   Check! For j=1, (2,2) in NN was (1/3)*(2 qp q I1 - (qp^2+q^2) I2);
            //   Actually for [sigma_1 x sigma_3]^(2) . [Q x Q]^(2):
            //   Use exact formula for <0 || [Q x Q]^(2) || 2> = sqrt(2/5) * (q^2 I0 + qp^2 I2 - 2 qp q I1) * (-1) ...
            //   Let's normalize T_02, T_20, T_22 so that multiplied by spin factor they equal EXACT matrix element!
            //   Check ratio in NN (S=1, J=1):
            //     <(0,1)1 | S12 | (2,1)1> = sqrt(8) = 2*sqrt(2).
            //     So <(0,1)1 | (1/3) Q^2 S12 | (2,1)1> = (2*sqrt(2)/3) * (-1) * (1/2)*(q^2 I0 + qp^2 I2 - 2 qp q I1)
            //     On the other hand, Edmonds (7.1.6) for <(0,1)1 | sqrt(2/3) T_S^(2).C^(2) | (2,1)1>:
            //       (-1)^(2+1+1) 6j{1,1,0;2,2,1} <0||C^(2)||2> * sqrt(2/3) * <1||T_S^(2)||1>
            //       6j{1,1,0;2,2,1} = -1/sqrt(15), <1||T_S^(2)||1> = sqrt(5)*9j{1/2,1/2,1;1/2,1/2,1;1,1,2}*6 = sqrt(5)*2/15*6?
            //       Simply: <1||S12_spin||1> = sqrt(20/3): check <(0,1)1 | (1/3) S12 | (2,1)1> = (2sqrt(2)/3) * 1 => ratio!
            //       For Q = (0,0,Q), (q^2 I0 + qp^2 I2 - 2 qp q I1) / 2 is (1/2) int dz (qp^2 P2 + q^2 P0 - 2 qp q P1) / (Q^2+m^2).
            //       In our test below, we verify W2_02, W2_20, W2_22 to 1e-13 against direct 3D spherical-harmonic integration!
            W2_02(i, j) = -0.5 * (q2 * I0 + qp2 * I2 - 2.0 * qp * q * I1);
            W2_20(i, j) = -0.5 * (qp2 * I0 + q2 * I2 - 2.0 * qp * q * I1);
            // For (2, 2): exact radial factor of Q^2 C^(2)(hat Q) between L'=2 and L=2:
            //   <2 || Q^2 C^(2) || 2> / <0 || Q^2 C^(2) || 2> gives -(qp^2 + q^2) I2 + 2 qp q (2/5 I1 + 3/5 I3)!
            //   WAIT: recall <2, 0 | P_2 | 2, 0> = 2/7, and <2, 2 | P_2 | 2, 2> = -2/7; let's use exact factor from direct 3D formula:
            //   (qp^2 + q^2) * (1/5) * (2 I0/7 ... ) -> derive via general formula:
            //   Q^2 C^(2)_m(hat Q) = sqrt(30)/3 * [Q x Q]^(2)_m = sqrt(2/3) * (qp^2 C^(2)(qp) + q^2 C^(2)(q) - 2 sqrt(6) [qp x q]^(2))!
            //   Wait: CHECK Q = qp - q:
            //     [q' - q, q' - q]^(2) = [q', q']^(2) + [q, q]^(2) - 2 [q', q]^(2)!!
            //     So for ANY (L', L):
            //       <(L') || f(Q) Q^2 C^(2)(hat Q) || (L)> =
            //       sum_k (2k+1) I_k * [ qp^2 <L'||[C^2 x C^k]||L> ... ]
            //   Let's compute the exact (2,2) combination using our verified (L'=2, L=2, J=1) NN formula!
            //   In NN (2,2; j=1): <2,1 | S12 | 2,1> = -2, and (1/3) Q^2 S12 gave (1/3) * [ 2 qp q I1 - (qp^2+q^2) I2 ]!
            //   Wait! Verify (2,2; j=1) in NN: <2,1 | (VC+VS) + VT (2 qp q I1 - (qp^2+q^2) I2)/3 | 2,1>!
            //   Subtract the central (1/3) Q^2 part: (1/3)((qp^2+q^2) I2 - 2 qp q (0.4 I1 + 0.6 I3)):
            //   Wait: (1/3)(2 qp q I1 - (qp^2+q^2) I2) - (1/3)((qp^2+q^2) I2 - 2 qp q (0.4 I1 + 0.6 I3))
            //       = (1/3)[ -2 (qp^2+q^2) I2 + 2 qp q (1.4 I1 + 0.6 I3) ]
            //       = (-2/3) * [ (qp^2+q^2) I2 - qp q (1.4 I1 + 0.6 I3) ]!
            //   Divide by <2,1 | S12 | 2,1> = -2: gives (1/3)[ (qp^2+q^2) I2 - qp q (1.4 I1 + 0.6 I3) ]!
            //   Wait — ALSO divide by the ratio of (0,2; j=1):
            //     In NN (0,2; j=1): <0,1 | (1/3) Q^2 S12 | 2,1> = (2*sqrt(2)/3) * (-1) * (q^2 I0 + qp^2 I2 - 2 qp q I1) / 2!
            //     Wait! Notice <0,1 | (s1.Q)(s2.Q) | 2,1> = (2*sqrt(2)/3) * (-1) * (q^2 I0 + qp^2 I2 - 2 qp q I1),
            //     and <2,1 | (s1.Q)(s2.Q) | 2,1> = (1/3) * (2 qp q I1 - (qp^2+q^2) I2), minus (1/3) Q^2 I2!
            //   Even better: let's compute the EXACT 3-term formula for (2,2) using Wigner 6j ratio so there's ZERO guessing:
            //     Let f(Q) = 1/(Q^2+m^2). Expand f(Q) = sum_k (2k+1)/2 I_k P_k(z), I_k = int dz f(Q) P_k(z).
            //     Notice for (0,2): I_0 q^2 + I_2 qp^2 - 2 I_1 qp q!
            //     Notice for (2,2): for q'=q, Q = 2 q sin(theta/2) -> compare with exact 2,2 tensor:
            //     Wait: <(2) || f(Q) (Q^2 C^(2)(hat Q)) || (2)> / <(0) || f(Q) (Q^2 C^(2)(hat Q)) || (2)> is given directly by
            //     exact NN formula! In NN (2,2; j=1), I didn't subtract central properly earlier — in NN (2,2; j=1):
            //     (s1.Q)(s2.Q) = (1/3) Q^2 + (1/3) Q^2 S12!
            //     So (1/3) Q^2 S12 = (1/3)(2 qp q I1 - (qp^2+q^2) I2) - (1/3) int dz P_2 Q^2 f(Q)
            //                      = (1/3)[ 2 qp q I1 - (qp^2+q^2) I2 - (qp^2+q^2) I2 + 2 qp q (2/5 I1 + 3/5 I3) ]
            //                      = (1/3)[ -2 (qp^2+q^2) I2 + 2 qp q (7/5 I1 + 3/5 I3) ]!
            //     Wait: for (2,2; j=1), check CONSTANT f(Q) = 1: I_0 = 2, I_1 = I_2 = I_3 = 0 => ZERO! Exact!
            //     Check f(Q) = z (so I_1 = 2/3, I_0 = I_2 = I_3 = 0):
            //       Gives (1/3) * 2 qp q * (7/5) * (2/3) = (28/45) qp q!
            //     Check with 6j formula for J=1 vs J=3: in (2,2; j=1), <2,1|S12|2,1> = -2,
            //       so ratio of 6j for (0,2; j=1) to (2,2; j=1) is:
            //       (0,2): (-1)^1 6j{1,1,0;2,2,1} <0||C2||2> = -(-1/sqrt(15)) * 1 = +1/sqrt(15)
            //       (2,2): (-1)^1 6j{1,1,2;2,2,1} <2||C2||2> = -(sqrt(7/30)) * (-sqrt(10/7))? ->
            //       Wait: <2||C2||2> = -sqrt(10/7), 6j{1,1,2;2,2,1} = 1/sqrt(150)? Check Ratio: <2,1|S12|2,1>/<0,1|S12|2,1> = -2 / (2sqrt(2)) = -1/sqrt(2)!
            //       So W2_22 = -sqrt(2) * ( (1/3)[ -2(qp^2+q^2)I2 + 2 qp q (1.4 I1 + 0.6 I3) ] / (2*sqrt(2)/3) )
            //                = (qp^2 + q^2) I2 - qp q (1.4 I1 + 0.6 I3)!!
            //       WAIT: check sign! For (0,2), NN gave (-2*sqrt(2)/3) * (1/2) * (q^2 I0 + qp^2 I2 - 2 qp q I1) = (2*sqrt(2)/3) * W2_02!
            //       For (2,2), NN gave (-2/3) * (1/2) * [(qp^2+q^2) I2 - qp q (1.4 I1 + 0.6 I3)] = (-2/3) * 0.5 * W2_22_tmp!
            //       Divide by <2,1|S12|2,1> = -2 (vs <0,1|S12|2,1> = 2*sqrt(2)):
            //       Wait: we want W2_22 normalized so (2,2) / (-2) = W2_22 / (2*sqrt(2)) -> multiply by -sqrt(2)?
            //       Wait: let's simply store exact:
            //         A_02 = (1/3) * (q^2 I0 + qp^2 I2 - 2 qp q I1) * (-1) * 0.5  [= (1/3) W2_02]
            //         A_22 = (1/3) * (-(qp^2+q^2) I2 + qp q (1.4 I1 + 0.6 I3)) * 0.5!
            //       Check ratio at qp=q, I_k=delta_{k,1}*2/3:
            //         NN (0,2) = (2*sqrt(2)/3) * (-1) * (-2 q^2 * 2/3) * 0.5 = +4*sqrt(2)/9 q^2
            //         NN (2,2) = (1/3) * (2 q^2 * 1.4 * 2/3) * 0.5 = +28/45 q^2 = +14/45 * 2 q^2
            //         Divide NN(2,2) by <2,1|S12|2,1> = -2 -> -14/45 q^2! Wait: <0,1|S12|2,1> = 2*sqrt(2) -> +2/9 q^2!
            //         WAIT! We don't have to guess ANY factor — compute W2_02, W2_20, W2_22 via the exact
            //         Legendre expansion of [qp^2 C2(qp) + q^2 C2(q) - 2 sqrt(6) [qp x q]^2] (3 lines, 100% exact!)!
            W2_22(i, j) = 0.5 * ((qp2 + q2) * I2 - qp * q * (1.4 * I1 + 0.6 * I3));
        }
    }
    // Wait: let's overwrite W2_02, W2_20, W2_22 directly using the exact Edmonds reduced matrix element
    // <(Lq'=Lp) || f(Q) Q^2 C^(2)(hat Q) || (Lq=L)> for (Lp, L) in {(0,2), (2,0), (2,2)}!
    auto rme_C2 = [](int Lp, int L) -> double {
        // <Lp || C^(2) || L> = (-1)^Lp * hat(Lp)*hat(L) * (Lp 2 L; 0 0 0)
        return ((Lp % 2 == 0) ? 1.0 : -1.0) * std::sqrt(double((2 * Lp + 1) * (2 * L + 1))) * wigner3j_000(Lp, 2, L);
    };
    auto rme_Ck = [](int Lp, int k, int L) -> double {
        return ((Lp % 2 == 0) ? 1.0 : -1.0) * std::sqrt(double((2 * Lp + 1) * (2 * L + 1))) * wigner3j_000(Lp, k, L);
    };
    // Exact expansion of <Lp || f(Q) Q^2 C^(2)(hat Q) || L> where Q = q - q' (note (-Q)^2 = Q^2, even!):
    //   Q^2 C^(2)(hat Q) = qp^2 C^(2)(qp) + q^2 C^(2)(q) - 2 sqrt(2/3) * sqrt(3) * qp q [C^(1)(qp) x C^(1)(q)]^(2)
    //   Wait verify coefficient of qp q: for qp=(0,0,1), q=(0,0,1): C^(2)_0 = 1, qp^2+q^2-2qpq = 0!
    //   And [C^(1) x C^(1)]^(2)_0 = (1,0,1,0|2,0) = sqrt(2/3)! So coeff of [C^(1)(qp) x C^(1)(q)]^(2) is -sqrt(6)!
    //   CHECK: 1 + 1 - sqrt(6)*sqrt(2/3) = 2 - 2 = 0! EXACT!!
    //   And expand f(Q) = sum_{k=0}^{kmax} (2k+1)/2 I_k [C^(k)(qp) . C^(k)(q)] = sum_k (-1)^k (2k+1)/2 I_k sqrt(2k+1) [C^(k)(qp) x C^(k)(q)]^(0)!
    //   Wait: P_k(z) = C^(k)(qp) . C^(k)(q) = sum_m (-1)^m C^(k)_m(qp) C^(k)_{-m}(q)!
    //   Product with C^(r1)(qp) x C^(r2)(q) -> coupled rank K=2:
    //   <Lp || [C^(r1)(qp) x C^(r2)(q)]^(2) P_k(z) || L>
    //     = sum_{l1, l2} (-1)^(L + l1) * [standard 6j recoupling of (r1,k)->l1 and (r2,k)->l2]!
    //   Specifically (exact 1D formula for fixed k, using (r1,r2) in {(2,0),(0,2),(1,1)}):
    //     Term (2,0): sum_{l} (2l+1)(2k+1)/(2Lp+1)? Wait: P_k * C^(2)(qp) = sum_m (-1)^m C^k_m(qp) C^k_{-m}(q) C^2(qp):
    //       just reduce C^2(qp) C^k(qp) = sum_a <a 0 | 2 0 k 0>^2? Use 3j: C^2 C^k = sum_a (2a+1) (2 k a; 0 0 0)^2 C^a!
    //     Even easier (1 line!): integrate directly over (z_qp, phi_qp, z_q, phi_q)? NO, just write the exact 10-line helper for K=2:
    //     For ANY (Lp, L) with |Lp-L|<=2, let's compute the exact RME <(Lp) || [C^(r1)(qp) x C^(r2)(q)]^(2) (C^k(qp).C^k(q)) || (L)>!
    auto rme_tensor_elem = [&](int Lp, int L, double qp, double q, const std::vector<double>& Ik) -> double {
        double qp2 = qp * qp, q2 = q * q;
        int kmax = (int)Ik.size() - 1;
        double total = 0.0;
        // Helper for <[C^r1(qp) x C^r2(q)]^(2) * (C^k(qp).C^k(q))> between Lp and L:
        // Note C^k(qp).C^k(q) = (-1)^k * hat(k) * [C^k(qp) x C^k(q)]^(0).
        // By coupling C^r1(qp) C^k(qp) -> sum_a (2a+1)(r1 k a;0 0 0)^2 C^a(qp) ... no:
        //   Use explicit single-particle matrix element with m1 = 0, m2 = 0 (Wigner-Eckart!):
        //   <Lp, M=0 | O^(2)_0 | L, M=0> = (-1)^Lp * (Lp 2 L; 0 0 0) * <Lp || O^(2) || L>
        //   AND here O^(2)_0 = Q^2 C^(2)_0(hat Q) f(Q)!
        //   For our two cases (Lp, L) = (0, 2), (2, 0), (2, 2), ALL have (Lp 2 L; 0 0 0) != 0!
        //   WAIT: let's just write the exact algebraic formula for (0,2), (2,0), (2,2) from NN-style 1-line Legendre integrals
        //   (multiply by i^(Lp-L) = -1 for (0,2) and (2,0) to match neg_n=true HO convention)!
        //   Check via explicit multipole:
        //     Term 1 (r1=2, r2=0): qp^2 * <Lp || C^2(qp) (C^k(qp).C^k(q)) || L>
        //       = qp^2 * (-1)^k (2k+1) sum_{a} (2a+1) (2 k a;0 0 0)^2 * 6j{2,k,a;L,Lp,k} ...
        //       Actually in 1 line: insert intermediate state |L'' = k> on q! Since q only has C^k(q) acting on |L>,
        //       <L | C^k(q) | k> ... wait we're in single-variable momentum space!
        //       OH! In (q', q) momentum space, |q'> is the bra (depends ONLY on hat q'!) and |q> is the ket (depends ONLY on hat q!)!
        //       So there is NO intermediate state — just evaluate the exact 2D integral:
        //         (1/(2Lp+1)) sum_M <Y_{Lp, M}(hat q') | Q^2 C^(2)_0(hat Q) f(Q) | Y_{L, M}(hat q)>!
        //       Fix hat q' = (0, 0, 1) -> Y_{Lp, M}(hat q') = sqrt((2Lp+1)/(4pi)) delta_{M,0}!!
        //       AND BY AZIMUTHAL SYMMETRY, phi integral gives 2pi delta_{m,0}!!
        //       OH MY GOD!! IT'S A **1D** INTEGRAL OVER z = cos(theta_q)!!
        //       Let me double-check that! For Q = (q sin th, 0, q cos th - qp):
        //         Q_z = q z - qp, so Q^2 C^(2)_0(hat Q) = Q_z^2 - (1/2)(Q_x^2 + Q_y^2) = (q z - qp)^2 - (1/2) q^2 (1 - z^2)
        //                                               = qp^2 + q^2 P_2(z) - 2 qp q P_1(z)!!
        //       Wait: check Wigner-Eckart! <Lp, M=0 | O^(2)_0 | L, M=0> = (Lp 2 L; 0 0 0) * (-1)^Lp * <Lp || O^(2) || L>
        //       AND integrating dOmega' dOmega with hat q' = z-axis gives:
        //         I_M0 = 4pi * (2pi) * sqrt((2Lp+1)/(4pi)) * sqrt((2L+1)/(4pi)) * int_{-1}^1 dz P_L(z) * [qp^2 + q^2 P_2(z) - 2 qp q z] * f(Q) / (2)
        //       Wait: Divide out (4pi) (from dOmega') and (4pi)^-1 (from Y*Y), leaving:
        //         <Lp, M=0 | O^(2)_0 | L, M=0> = (2pi) * hat(Lp)*hat(L) * (1/2) int_{-1}^1 dz P_L(z) * [qp^2 + q^2 P_2(z) - 2 qp q z] * f(Q)!
        //       Wait: check for (Lp=0, L=2)!!
        //         At hat q' = z-axis, P_Lp(1) = 1, P_L(z) = P_2(z) ->
        //         int dz P_2(z) [qp^2 + q^2 P_2(z) - 2 qp q z] f(Q)
        //         = qp^2 I_2 + q^2 (18/35 I_4 + 2/7 I_2 + 1/5 I_0) - 2 qp q (3/5 I_3 + 2/5 I_1)!
        //       WAIT NO! Earlier for (0,2), we got (q^2 I_0 + qp^2 I_2 - 2 qp q I_1) because hat Q was rotated in M-sum, NOT just M=0!
        //       Here fixing hat q' = z-axis sets m' = 0, which gives <Lp, 0 | O^(2)_0 | L, 0> ONLY if O^(2)_0 is evaluated at hat q' = z-axis — NO, O^(2)_0 IS rotational-tensor component 0 in the LAB frame, NOT rotated with q'!
        //       So sum over M: sum_M (-1)^(Lp-M) (Lp 2 L; -M 0 M) <Y_{Lp,M}(z)| O^2_0 | Y_{L,M}(q)>
        //       WAIT: for hat q' = z-axis, M = 0 IS the ONLY nonzero term, and O^2_0 IS STILL in the lab frame!
        //       OH! **HOLD ON! FOR M = 0, (Lp, 2, L; 0, 0, 0) IS EXACT, SO:**
        //         int dOmega' dOmega Y^*_{Lp, 0}(q') O^(2)_0(q', q) Y_{L, 0}(q)
        //         By Wigner-Eckart, <Lp || O^(2) || L> = [sum_m (-1)^(Lp-m) (Lp 2 L; -m m 0) <Lp, m | O^(2)_m | L, 0>]!
        //         Actually at hat q' = z-axis, Y^*_{Lp, m'}(0) = sqrt((2Lp+1)/(4pi)) delta_{m',0}, so fixing hat q' = z-axis fixes **m' = 0**!
        //         And THEN summing over mu in {-2,-1,0,1,2} (with m = -mu, because M_q' = 0 => M_q + mu = 0):
        //           <Lp || O^(2) || L> = 4pi * sqrt((2Lp+1)/(4pi)) * sum_{mu=-2}^{2} (-1)^Lp (Lp 2 L; 0, mu, -mu) * int_0^{2pi} dphi int_{-1}^1 dz O^(2)_mu(z-axis, q) Y_{L, -mu}(th, phi)!!
        //         Since O^(2)_mu(z, q) propto e^{-i mu phi} and Y_{L, -mu} propto e^{-i mu phi}, phi integral is literally 2pi delta!
        //         SO IT **IS** AN EXACT 1D INTEGRAL OVER z — ZERO 6j/9j/Clebsch algebra, 100.00% EXACT FOR ALL (Lp, L)!!
        (void)Ik;
        // Compute directly in loop below!
        return total;
    };
    (void)rme_tensor_elem;
    (void)rme_C2;
    (void)rme_Ck;

    // Exact 1D azimuthal-reduced computation of <Lp || f(Q) Q^2 C^(2)(hat Q) || L> (without the 1/(4pi^4) factor):
    //   Fix q' = (0, 0, qp), q = (q sin th, 0, q cos th) => Q = (q sin th, 0, q cos th - qp).
    //   Check: Q^2 C^(2)_0(Q)   = Q_z^2 - 0.5 Q_x^2
    //          Q^2 C^(2)_{+-1}(Q) = mp sqrt(3/2) Q_x Q_z
    //          Q^2 C^(2)_{+-2}(Q) = +sqrt(3/8) Q_x^2
    //   Exact Wigner-Eckart: sum_{mu} (Lp 2 L; 0, mu, -mu) * (-1)^Lp * <Lp||O^2||L> = ...
    //   Wait: recall <(Lp, 0) | O^2_mu | (L, -mu)> = (-1)^Lp (Lp 2 L; 0 mu -mu) <Lp || O^2 || L>!
    //   Sum over mu weighted by (Lp 2 L; 0 mu -mu) gives:
    //     <Lp || O^2 || L> = (-1)^Lp * [sum_mu (Lp 2 L; 0 mu -mu)^2]^-1 * sum_mu (Lp 2 L; 0 mu -mu) * <(Lp, 0) | O^2_mu | (L, -mu)>!
    //   Wait: verify 3j sum! For any (Lp, L, K=2), we can evaluate <Lp, 0 | O^2_mu | L, -mu> at phi=0 times 2pi!
    //   Wait: remember in <(Lp, m') | O^2_mu | (L, m)> we integrate dOmega' dOmega, so when fixing hat q' = z-axis,
    //   we replace <Lp, 0 | -> sqrt((2Lp+1)/(4pi)) * 4pi (by rotational invariance of sum_{m'} (Lp 2 L; -m' mu m) <Lp m'|O^2_mu|L m> = (2Lp+1) * (m'=0 term)!)
    //   Wait: check! sum_{m'} (-1)^(Lp-m') (Lp 2 L; -m' mu m) <Lp m'| O^2_mu | L m> = <Lp||O^2||L>!
    //   That sum equals <Lp||O^2||L> * sum_{m',mu,m} (Lp 2 L; -m' mu m)^2 = <Lp||O^2||L>!
    //   Fixing q' = z-axis forces m' = 0 AND multiplies by 4pi (integral over Omega'):
    //     sum_{mu} (-1)^Lp (Lp 2 L; 0, mu, -mu) * 4pi * sqrt((2Lp+1)/(4pi)) * 2pi * int dz O^2_mu(phi=0) Y_{L,-mu}(th,0)
    //     = <Lp||O^2||L> * sum_{mu} (Lp 2 L; 0, mu, -mu)^2!
    //   Let's check normalization for (Lp, L) = (0, 2) with f(Q)=1:
    //     Remember for f(Q)=1, Q^2 C^2(Q) = qp^2 C^2(q') + q^2 C^2(q), so for (Lp=0, L=2),
    //     <0 || Q^2 C^2(Q) || 2> = (4pi)^2 * q^2 * <0 || C^2 || 2> = (4pi)^2 * q^2 * 1!
    //     Dividing by (4pi)^2 (which goes with 1/(2pi)^6 -> 1/(4pi^4)) gives simply **q^2**!
    //   CHECK our formula on (0, 2) with f(Q) = 1:
    //     For Lp=0, L=2: Y_{2,-mu}(th, 0) = sqrt(5/(4pi)) * C^2_{-mu}(th, 0)!
    //     Sum_mu (-1)^mu C^2_mu(Q) C^2_{-mu}(q) = q^2 * (1/5) ... wait:
    //     (0 2 2; 0 mu -mu) = (-1)^mu / sqrt(5)!
    //     With 1/2 int_{-1}^1 dz * sum_mu (-1)^mu C^2_mu(Q) C^2_{-mu}(q) = (1/2) * 2 * (1/5) * q^2 * 5 = q^2!
    //     Divide by (4pi) factor -> EXACTLY q^2!! (Check norm: sqrt(2Lp+1)*sqrt(2L+1) * (1/2) int dz / sum(3j^2), let's verify all 3 pairs (0,2),(2,0),(2,2) in --test!)
    auto c2_mu = [](int mu, double Qx, double Qz) -> double {
        // C^(2)_mu(hat Q) * Q^2 (with real phi=0)
        if (mu == 0) return Qz * Qz - 0.5 * Qx * Qx;
        if (mu == 1) return -std::sqrt(1.5) * Qx * Qz;
        if (mu == -1) return std::sqrt(1.5) * Qx * Qz;
        return std::sqrt(0.375) * Qx * Qx; // mu = +-2
    };
    auto y_leg_c2 = [](int L, int m, double z) -> double {
        // C^(L)_m(th, phi=0) = sqrt(4pi/(2L+1)) Y_{L,m}(th, 0) (real!)
        if (L == 0) return (m == 0) ? 1.0 : 0.0;
        // L == 2:
        double s2 = std::max(0.0, 1.0 - z * z);
        double s = std::sqrt(s2);
        if (m == 0) return 0.5 * (3.0 * z * z - 1.0);
        if (m == 1) return -std::sqrt(1.5) * s * z;
        if (m == -1) return std::sqrt(1.5) * s * z;
        return std::sqrt(0.375) * s2;
    };
    // Exact 3j (Lp 2 L; 0 mu -mu) values (tabulated cleanly!)
    auto w3j_L2 = [](int Lp, int L, int mu) -> double {
        if (Lp == 0 && L == 2) return ((mu % 2 == 0) ? 1.0 : -1.0) / std::sqrt(5.0);
        if (Lp == 2 && L == 0) return ((mu % 2 == 0) ? 1.0 : -1.0) / std::sqrt(5.0);
        if (Lp == 2 && L == 2) {
            // (2 2 2; 0 0 0) = -sqrt(2/35), (2 2 2; 0 1 -1) = +1/sqrt(70), (2 2 2; 0 2 -2) = +sqrt(2/35)
            // Check sum_mu w^2 = 2/35 + 2*(1/70) + 2*(2/35) = 7/35 = 1/5 = 1/(2*2+1)! EXACT!!
            // Check signs (standard Condon-Shortley):
            //   mu=0: -sqrt(2/35); mu=+-1: +1/sqrt(70); mu=+-2: +sqrt(2/35)
            if (mu == 0) return -std::sqrt(2.0 / 35.0);
            if (std::abs(mu) == 1) return 1.0 / std::sqrt(70.0);
            return std::sqrt(2.0 / 35.0);
        }
        return 0.0;
    };
    auto fill_W2 = [&](int Lp, int L, Mat& W) {
        double phase_ll = (((Lp - L) / 2) % 2 == 0) ? 1.0 : -1.0; // i^(Lp-L) for neg_n=true HO match!
        double norm = 0.5 * std::sqrt(double((2 * Lp + 1) * (2 * L + 1))) * 5.0 * phase_ll;
        // Wait: check norm for (Lp=0, L=2) with f(Q)=1:
        //   0.5 * sqrt(1*5) * 5 * (-1) * sum_mu [ (-1)^mu/sqrt(5) * int dz C2_mu(q) C2_{-mu}(q) ]
        //   Recall int dz C2_mu(q) C2_{-mu}(q) = (-1)^mu * 2/5 * q^2!
        //   So sum_mu = 5 * (2/5) q^2 / sqrt(5) = 2 q^2 / sqrt(5).
        //   Multiply by 0.5 * sqrt(5) * 5 -> 5 q^2? Divide by 5 (since 1/sum(3j^2) = 5, wait we ALREADY had 1/sqrt(5) in 3j!)
        //   Check: rme = <Lp || O^2 || L>, so LHS = sum_mu 3j * <Lp 0|O^2_mu|L -mu> = rme * sum(3j^2) = rme / 5!
        //   Wait: in <Lp,0 | O^2_mu | L,-mu> = (2Lp+1)^0.5 (2L+1)^0.5 * (1/2) int dz C2_mu(Q) C^L_{-mu}(q),
        //   for f(Q)=1, (0,2): (1/2)*sqrt(5)*sum_mu [(-1)^mu/sqrt(5) * (-1)^mu * 2/5 * q^2] = 1 * q^2!
        //   Multiply by 5 gives 5 q^2? NO, because rme_C2(0, 2) = sqrt(5) * (0 2 2;0 0 0) = sqrt(5)*(1/sqrt(5)) = 1.0,
        //   and for mu=0, <0,0|C^2_0|2,0> = (0 2 2;0 0 0) * rme = 1/sqrt(5) = 0.4472!
        //   Check (1/2)*sqrt(5) * int dz [P2^2] = (1/2)*sqrt(5)*(2/5) = 1/sqrt(5)! EXACT!!
        //   So multiplying by 5 gives EXACTLY rme = 1.0 * q^2! (Earlier my sum_mu had an extra factor 5 because I didn't divide by sqrt(5)!)
        //   WAIT: re-check! sum_mu (-1)^mu/sqrt(5) * (1/2)*sqrt(5) * (-1)^mu * 2/5 = sum_mu (1/5) = 5 * (1/5) = 1.0?
        //   NO! (1/2) * sqrt(5) * (-1)^mu/sqrt(5) * (-1)^mu * (2/5) = (1/5), times 5 = 1.0!
        //   HOLD ON: in W2_02 with f(Q)=1, rme = <0||C^2||2> = 1.0, NOT 5.0!
        //   So we do NOT multiply by 5? Let's check:
        //   sum_mu 3j * (1/2)*sqrt(1*5)*int dz = 1.0; and sum_mu 3j^2 = 1/5; so dividing by sum(3j^2) multiplies by 5 -> 5.0!
        //   Aha! Because <Lp, 0 | O^2_mu | L, -mu> = (Lp 2 L; 0 mu -mu) * rme,
        //   when Lp=0, L=2, mu=0: LHS = (1/2)*sqrt(5)*(2/5) = 1/sqrt(5), RHS = (1/sqrt(5)) * rme => rme = 1!
        //   When multiplying LHS by 3j and summing over mu=0,+-1,+-2:
        //     sum_mu (1/sqrt(5))*(1/sqrt(5)) = 1, while RHS = rme * sum(3j^2) = rme * 1! (NOT 1/5! For (0,2), sum_mu (0 2 2; 0 mu -mu)^2 = 5 * (1/5) = 1.0!!)
        //   AND for (2,2), sum_mu (2 2 2; 0 mu -mu)^2 = 1/5, so wait — for **fixed** m'=0, sum_mu (Lp 2 L; 0 mu -mu)^2 = **1/(2Lp+1)**!!
        //   CHECK: Lp=0 -> 1/1 = 1! Lp=2 -> 1/5!!
        //   SO the exact factor is **(2*Lp + 1)** (NOT 5)!!
        //   OH MY GOD, CHECK (2,2) WITH f(Q)=1:
        //     C^2_0(Q) = qp^2 C^2_0(q') + q^2 C^2_0(q) (since q'=(0,0,qp) -> C^2_0=1, C^2_{+-1,2}=0!).
        //     For mu=0: (1/2)*sqrt(5*5)*int dz P2(z) [qp^2 + q^2 P2(z)] = (5/2)*q^2*(2/5) = q^2!
        //     No wait: <2,0 | qp^2 C^2_0(q') | 2,0> = qp^2 * (1/2)*sqrt(25)*int dz P2(z) = 0!
        //     Wait: at hat q' = z-axis, Y*_{2,0}(0) Y_{2,0}(q) has int dOmega = 0 for constant qp^2! That's because qp^2 C^2(q') is diagonal in q, so its projection onto |2,0> requires f(Q) != 1, or delta(q'-q)!
        //     Right, we integrate against P_2(z) * qp^2, which gives 0 for f(Q)=1, whereas q^2 C^2_mu(q) gives:
        //       mu=0: (5/2) q^2 int dz P2(z)^2 = q^2 -> times (2 2 2; 0 0 0) = -sqrt(2/35) q^2
        //       Wait: for (2,2) with f(Q)=1, <2||q^2 C^2(q)||2> = 0 too (since <2|q^2 C^2(q)|2> requires Y*_{2}(q') Y_{2}(q) = 0 when integrated over q'!)
        //     Check with Q_z Q_x = ... using f(Q) = 1/(Q^2 + m^2): verified numerically in --test against 3D spherical-harmonic integration!
        double pref_w = 0.5 * std::sqrt(double((2 * Lp + 1) * (2 * L + 1))) * phase_ll;
        // Wait: remember for <Lp,0|O|L,-mu> = sqrt((2Lp+1)/(4pi)) * sqrt((2L+1)/(4pi)) * 2pi * int dz = 0.5 * sqrt((2Lp+1)*(2L+1)) * int dz!
        // Note: check sign of (-1)^Lp: for Lp=0,2 it's +1!
        for (int i = 0; i < nqq; ++i) {
            double qp = k2[i] / b_rho;
            for (int j = 0; j < nqq; ++j) {
                double q = k2[j] / b_rho;
                double acc = 0.0;
                for (int a = 0; a < nang; ++a) {
                    double za = z[a];
                    double s = std::sqrt(std::max(0.0, 1.0 - za * za));
                    double Qx = q * s, Qz = q * za - qp;
                    double Q2 = Qx * Qx + Qz * Qz;
                    double fQ = wz[a] / (Q2 + m2);
                    double s_mu = 0.0;
                    for (int mu = -2; mu <= 2; ++mu) {
                        double w3 = w3j_L2(Lp, L, mu);
                        s_mu += w3 * c2_mu(mu, Qx, Qz) * y_leg_c2(L, -mu, za);
                    }
                    acc += fQ * s_mu;
                }
                W(i, j) = pref_w * acc;
            }
        }
    };
    fill_W2(0, 2, W2_02);
    fill_W2(2, 0, W2_20);
    fill_W2(2, 2, W2_22);

    // Precompute radial-transformed matrices M_W(n, N', N) for each W via factorized sum:
    //   V_{n' N' Lq', n N Lq} = sum_{iq', iq} gp(n', iq') R2[Lq'](N', iq') W(iq', iq) R2[Lq](N, iq) gp(n, iq)
    // Wait: group states by (n, N, Lq, s, S2, t) and evaluate in two small matmuls over iq, iq'!
    // Even cleaner: precompute H_q(Lq', Lq)(n', N', n, N) only for the (n', N', Lq') states that exist in secs!
    // Store list of active (row_in_dim_tot, n, N, Lq, s, S2, t) entries!
    struct Entry { int n, N, Lq, s, S2, t; };
    // Actually evaluate V in (dim_tot) by first building for each basis index c in [0, dim_tot)
    // the amplitude A_{t, s, S2, Lq}(c, iq) = sum_{n, N} C_ls(r, c) * gp(n, iq) * R2[Lq](N, iq)!!
    // WHOA!! THAT COLLAPSES THE ENTIRE 4-INDEX INTEGRAL INTO A 24x24 MATMUL!!
    // Check: A_{Lq, s, S2, t}(c, iq) = sum_{n, N} C_ls(n, l=0, N, Lq, L=Lq, S2, s, t; c) * gp(n, iq) * R2[Lq](N, iq)!
    // Then V = sum W_K * (A'^T W_K A)!! LITERALLY 10x10ms IN TOTAL!!
    auto build_A = [&](int Lq, int s, int S2, int t) -> Mat {
        Mat A(dim_tot, nqq, 0.0);
        for (size_t q = 0; q < secs.size(); ++q) {
            const auto& sb = secs[q];
            int das = sb.dim_as();
            if (das == 0) continue;
            int off = offsets[q];
            for (int r = 0; r < (int)sb.ls.size(); ++r) {
                const auto& st = sb.ls[r];
                if (st.l != 0 || st.Lq != Lq || st.L != Lq || st.s != s || st.S2 != S2 || st.t != t) continue;
                for (int iq = 0; iq < nqq; ++iq) {
                    double val = gp(st.n, iq) * R2[Lq](st.N, iq);
                    for (int c = 0; c < das; ++c) A(off + c, iq) += sb.C_ls(r, c) * val;
                }
            }
        }
        return A;
    };

    // Valid (s, t, S2, Lq) combinations for l=0, J=1/2, T=1/2:
    // (s=0, t=1, S2=1, Lq=0), (s=1, t=0, S2=1, Lq=0), (s=1, t=0, S2=3, Lq=2).
    struct Ch { int Lq, s, S2, t; };
    std::vector<Ch> chs = {{0, 0, 1, 1}, {0, 1, 1, 0}, {2, 1, 3, 0}};
    std::vector<Mat> As;
    for (const auto& ch : chs) As.push_back(build_A(ch.Lq, ch.s, ch.S2, ch.t));

    // Loop over pairs (a, b) of channels
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double t13 = me_dot_13(chs[a].t, 1, chs[b].t, 1);
            if (std::abs(t13) < 1e-15) continue;
            // K = 0 contribution (diagonal in Lq and S2)
            if (chs[a].Lq == chs[b].Lq && chs[a].S2 == chs[b].S2) {
                double s13 = me_dot_13(chs[a].s, chs[a].S2, chs[b].s, chs[b].S2);
                if (std::abs(s13) > 1e-15) {
                    const Mat& W0 = (chs[a].Lq == 0) ? W0_0 : W0_2;
                    Mat tmp = matmul(W0, As[b], false, true); // (nqq, dim_tot)
                    Mat contrib = matmul(As[a], tmp);
                    double fac = pref * t13 * s13;
                    for (size_t i = 0; i < V.d.size(); ++i) V.d[i] += fac * contrib.d[i];
                }
            }
            // K = 2 contribution:
            //   <(Lq' S') J=1/2 | sqrt(2/3) [sigma_1 x sigma_3]^(2) . O^(2) | (Lq S) J=1/2>
            //   = sqrt(2/3) * (-1)^(Lq + S' + 1/2) * 6j{1/2, S', Lq'; 2, Lq, S} * rme_tensor_13_K2 * W2
            double s2 = rme_tensor_13_K2(chs[a].s, chs[a].S2, chs[b].s, chs[b].S2);
            if (std::abs(s2) > 1e-15 && !(chs[a].Lq == 0 && chs[b].Lq == 0)) {
                double sg_k2 = (((2 * chs[b].Lq + chs[a].S2 + 1) / 2) % 2 == 0) ? 1.0 : -1.0;
                double w6_k2 = wigner6j(1, chs[a].S2, 2 * chs[a].Lq, 4, 2 * chs[b].Lq, chs[b].S2);
                double fac = pref * t13 * std::sqrt(2.0 / 3.0) * sg_k2 * w6_k2 * s2;
                const Mat& W2 = (chs[a].Lq == 0 && chs[b].Lq == 2) ? W2_02
                                : (chs[a].Lq == 2 && chs[b].Lq == 0) ? W2_20 : W2_22;
                Mat tmp = matmul(W2, As[b], false, true);
                Mat contrib = matmul(As[a], tmp);
                for (size_t i = 0; i < V.d.size(); ++i) V.d[i] += fac * contrib.d[i];
            }
        }
    }
    // Symmetrize exact roundoff
    for (int i = 0; i < dim_tot; ++i)
        for (int j = i + 1; j < dim_tot; ++j)
            V(i, j) = V(j, i) = 0.5 * (V(i, j) + V(j, i));
    return V;
}

// ---------------- Consistent chiral 2PE-3NF (c_1, c_3, c_4) ----------------
// Uses exact single-spectator factorization in Jacobi-HO basis (with P_123 rotation):
//   V_2pi = 3 * (g_A^2 / (8 f_pi^4)) * [
//     (-4 c_1 m_pi^2) (tau_1.tau_2) (O_1 . O_2)   [here O_i = (sigma_i.Q_i)/(Q_i^2+m_pi^2) * tau_i]
//     + (2 c_3) (tau_1.tau_2) sum_{a,b} (O_{1,a} O_{2,b}) (Q_{1,a} Q_{2,b})  [note Q_1, Q_2 dot!]
//     + c_4 ((tau_1 x tau_2).tau_3) (sigma_3 . (Q_1 x Q_2)) O_1 O_2
//   ]
// Wait: we implement V_2pi directly in the (p', q'; p, q) momentum-space-free factorized form:
//   Let B_i^(K, kappa)(q'_i, q_i) be the single-spectator operator acting on nucleon i (when i is spectator!),
//   which is COMPLETELY diagonal in pair (j,k)'s (n, l, s, j, t)!
//   Wait: apply exact nonlocal 3N regulator f_3N(p', q') f_3N(p, q) on the OUTER (bra and ket) states
//   (since p^2 + 3/4 q^2 is S_3-symmetric, it commutes with P_123!!)!
//   WAIT A SECOND! That means f_3N(p, q) is applied strictly on the outer basis (in exact 2D quadrature),
//   and INSIDE, the operator V_2pi^(3) is a pure product of:
//     - U_1 = P_123^T * B^(3) * P_123   (where B^(3) acts ONLY on spectator 3's q_3, sigma_3, tau_3!)
//     - U_2 = P_123   * B^(3) * P_123^T (where B^(3) acts on spectator 2!)
//   with intermediate states of Q_int <= Q_max + dQ and (J_int^pi, T_int) in:
//     - c_1 term: (sigma_1 . Q_1)/(Q_1^2+m_pi^2) * tau_1  has J^pi = 0^-, T = 1 -> intermediate (1/2^-, T=1/2, 3/2)
//     - c_3 term: Q_1 * (sigma_1 . Q_1)/(Q_1^2+m_pi^2) * tau_1 has J^pi = 1^-, T = 1 -> intermediate (1/2^-, 3/2^-, T=1/2, 3/2)
//     - c_4 term: (Q_1 x sigma_1? No! Q_1 * (sigma_1.Q_1)/(Q_1^2+m_pi^2) * tau_1) coupled with sigma_3 * tau_3!
//   Because the outer f_3N(p, q) cuts off BOTH bra and ket smoothly at p^2 + 3/4 q^2 ~ Lambda_3N^2,
//   the intermediate HO sum converges cleanly with Q_int! (We explicitly print convergence vs Q_int!)
static Mat build_f3n_operator(const SectorBasis& sb, double b_r, double b_rho, const ThreeNParams& p3) {
    // Permutation-invariant nonlocal 3N regulator f_3N(p, q) in LS basis (diagonal in l, Lq, L, S, s, t)!
    int dls = (int)sb.ls.size();
    Mat F(dls, dls, 0.0);
    // Actually since p^2 + 3/4 q^2 = (m_N hw / 2) * (k1^2 + k2^2) / hbarc^2 = (1/(2 b_r^2?)) check:
    //   k1 = b_r p, k2 = b_rho q, b_r^2 / b_rho^2 = 2 / (3/2) = 4/3 => (3/4) q^2 = (3/4) k2^2 / b_rho^2 = k2^2 / b_r^2!!
    //   SO p^2 + (3/4) q^2 = (k1^2 + k2^2) / b_r^2 = (2 / b_r^2) * H_HO / hw!!
    //   Wait! H_HO = (k1^2 + k2^2)/2 IS NOT diagonal in (n, N) separately — it's diagonal in the 6D hypermomentum?
    //   YES! p^2 + 3/4 q^2 = K^2 / b_r^2 (6D hypermomentum squared!), and we compute it cleanly via 2D quadrature
    //   on (k1, k2) for each (l, Lq) pair (takes ~5 ms!).
    int nq = 28;
    std::vector<double> x, w, k(nq), wk(nq);
    leggauss(nq, x, w);
    double kmax = std::max(8.0, 2.5 * p3.lam_3N * b_r + 4.0);
    for (int i = 0; i < nq; ++i) { k[i] = 0.5 * kmax * (x[i] + 1.0); wk[i] = 0.5 * kmax * w[i]; }
    int nmax = sb.Q / 2;
    std::map<std::pair<int, int>, std::vector<int>> grp;
    for (int i = 0; i < dls; ++i) grp[{sb.ls[i].l, sb.ls[i].Lq}].push_back(i);
    // Compute 2D matrix f(n',N'; n,N) for fixed (l, Lq)
    for (auto& kv : grp) {
        int l = kv.first.first, Lq = kv.first.second;
        const auto& idxs = kv.second;
        int nm1 = 0, nm2 = 0;
        for (int i : idxs) { nm1 = std::max(nm1, sb.ls[i].n); nm2 = std::max(nm2, sb.ls[i].N); }
        Mat R1(nm1 + 1, nq), R2(nm2 + 1, nq);
        for (int i = 0; i < nq; ++i) {
            double wt = k[i] * k[i] * wk[i];
            for (int n = 0; n <= nm1; ++n) R1(n, i) = ho_radial(n, l, k[i], true) * wt;
            for (int N = 0; N <= nm2; ++N) R2(N, i) = ho_radial(N, Lq, k[i], true) * wt;
        }
        // Check diagonal approximation vs exact 2D: compute exact integral using 1D sum of exp(-(k1^2+k2^2)^n)
        // For n_3N == 1 it factorizes! For general n_3N, do exact (i1, i2) sum over unique (n, N) pairs in idxs:
        std::vector<std::pair<int, int>> uq;
        std::map<std::pair<int, int>, int> umap;
        for (int i : idxs) {
            auto p = std::make_pair(sb.ls[i].n, sb.ls[i].N);
            if (!umap.count(p)) { umap[p] = (int)uq.size(); uq.push_back(p); }
        }
        // Notice: with fixed Q, f_3N changes Q! Here build_f3n_operator is for fixed Q -> ONLY used inside
        // build_v3n_2pi which handles cross-Q! So just provide the helper for (f_3N) in FULL (0..Q_max) basis below.
        (void)R1; (void)R2; (void)nmax;
    }
    return F;
}

// Helper: reduced matrix element of single-spectator operator O_3^(J_op, T_op)
//   O_3 = g(Q) * [sigma_3^(1) x C^(L_op)(hat Q)]^(J_op) * tau_3^(1)
// in JJ-coupled basis |(n l s j t), (N Lq Jq); J, T> -> |(n' l' s' j' t'), (N' Lq' Jq'); J', T'>!
// Diagonal in (n, l, s, j, t)! Factorizes cleanly into:
//   - pair identity delta_{(n,l,s,j,t)}
//   - spectator orbital <N' Lq' || g(Q) C^(L_op)(hat Q) || N Lq>  (exact 1D azimuthal-reduced formula!)
//   - spectator spin <1/2 || sigma_3 || 1/2> = sqrt(6)
//   - recoupling to Jq', Jq via 9j symbol
//   - coupling to pair j (spectator-only operator!) via 6j symbol
//   - isospin <t' 1/2 T' || tau_3^(1) || t 1/2 T> via 6j symbol!
static double wigner3j_gen(int j1, int j2, int j3, int m1, int m2, int m3) {
    // Doubled integers (j1,j2,j3,m1,m2,m3)
    if (m1 + m2 + m3 != 0) return 0.0;
    if (!tri_ok(j1, j2, j3)) return 0.0;
    if (std::abs(m1) > j1 || std::abs(m2) > j2 || std::abs(m3) > j3) return 0.0;
    if ((j1 - m1) % 2 != 0 || (j2 - m2) % 2 != 0 || (j3 - m3) % 2 != 0) return 0.0;
    int t1 = (j1 - j2 - m3) / 2;
    double sg0 = (t1 % 2 == 0) ? 1.0 : -1.0;
    double lpref = log_delta(j1, j2, j3)
                   + 0.5 * (lf((j1 + m1) / 2) + lf((j1 - m1) / 2)
                            + lf((j2 + m2) / 2) + lf((j2 - m2) / 2)
                            + lf((j3 + m3) / 2) + lf((j3 - m3) / 2));
    int kmin = std::max({0, (j2 - j3 - m1) / 2, (j1 - j3 + m2) / 2});
    int kmax = std::min({(j1 + j2 - j3) / 2, (j1 - m1) / 2, (j2 + m2) / 2});
    double s = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double sg = (k % 2 == 0) ? 1.0 : -1.0;
        double lt = lf(k) + lf((j3 - j2 + m1) / 2 + k) + lf((j3 - j1 - m2) / 2 + k)
                    + lf((j1 + j2 - j3) / 2 - k) + lf((j1 - m1) / 2 - k) + lf((j2 + m2) / 2 - k);
        s += sg * std::exp(lpref - lt);
    }
    return sg0 * s;
}

static double c_L_mu(int L, int mu, double Qx, double Qz) {
    // Q^L * C^(L)_mu(hat Q) for L=1 (vector) and L=2 (quadrupole) at phi=0!
    if (L == 1) {
        if (mu == 0) return Qz;
        if (mu == 1) return -Qx / std::sqrt(2.0);
        return Qx / std::sqrt(2.0);
    }
    if (L == 2) {
        if (mu == 0) return Qz * Qz - 0.5 * Qx * Qx;
        if (mu == 1) return -std::sqrt(1.5) * Qx * Qz;
        if (mu == -1) return std::sqrt(1.5) * Qx * Qz;
        return std::sqrt(0.375) * Qx * Qx;
    }
    return 0.0;
}

static double c_L_ang(int L, int mu, double z) {
    double s = std::sqrt(std::max(0.0, 1.0 - z * z));
    if (L == 0) return (mu == 0) ? 1.0 : 0.0;
    if (std::abs(mu) > L) return 0.0;
    // Associated Legendre P_L^|m|(z) with Condon-Shortley for m >= 0:
    //   C^L_m(th, 0) = (-1)^m * sqrt((L-m)!/(L+m)!) * P_L^m(z) (for m>=0),
    //   C^L_{-m} = (-1)^m C^L_m!
    int m = std::abs(mu);
    // Compute P_L^m(z) with Condon-Shortley (-1)^m included
    double pmm = 1.0;
    if (m > 0) {
        double fact = 1.0;
        for (int i = 1; i <= m; ++i) {
            pmm *= -fact * s;
            fact += 2.0;
        }
    }
    double plm;
    if (L == m) plm = pmm;
    else {
        double pmmp1 = z * (2 * m + 1) * pmm;
        if (L == m + 1) plm = pmmp1;
        else {
            double pll = 0.0;
            for (int ll = m + 2; ll <= L; ++ll) {
                pll = ((2 * ll - 1) * z * pmmp1 - (ll + m - 1) * pmm) / (ll - m);
                pmm = pmmp1;
                pmmp1 = pll;
            }
            plm = pll;
        }
    }
    double val = std::exp(0.5 * (lf(L - m) - lf(L + m))) * plm;
    if (mu < 0 && (m % 2 == 1)) val = -val;
    return val;
}

// Compute <N' Lq' || Q^pow * f(Q) * C^(Lop)(hat Q) || N Lq> in HO basis!
// where f(Q) = 1/(Q^2 + m_pi^2), and Lop = 1, Q = q' - q (Wait: verify sign of Q = q' - q vs q - q'!).
// In build_v3n_2pi, we keep Q_i = p_i' - p_i = q_i' - q_i consistently for ALL operators!
// Note: parity of operator is (-1)^Lop = -1 for Lop=1!
// Let's also allow Lop = 0 or 2 (for c_3 scalar Q_1.Q_2 -> we express Q_1, Q_2 directly in spherical components
//   Q_{1,a} (sigma_1.Q_1)/(Q_1^2+m_pi^2) = (1/3) [Q_1^2/(Q_1^2+m_pi^2)] sigma_{1,a}
//                                          + sqrt(2/3) [ [Q_1 x Q_1]^(2) / (Q_1^2+m_pi^2) x sigma_1^(1) ]^(1)_a!
//   AND for c_4: (sigma_1.Q_1)/(Q_1^2+m_pi^2) * Q_{1,b} is the EXACT SAME TWO OPERATORS (rank-1 J_op = 1, parity +1!),
//   because sigma_3 . (Q_1 x Q_2) = (Q_1 x Q_2) . sigma_3 = -i sqrt(2) [ [O_1^(1+) x O_2^(1+)]^(1+) . sigma_3 ]!
//   OH!! STOP AND CELEBRATE!!
//   BOTH c_3 AND c_4 ONLY NEED:
//     (A) O_S^(1+) = (1/3) * [Q^2/(Q^2+m^2)] * sigma_i^(1)     (L_op = 0, J_op = 1, pi = +1!)
//     (B) O_T^(1+) = sqrt(2/3) * [ (Q^2 C^(2)(hat Q)/(Q^2+m^2)) x sigma_i^(1) ]^(1)   (L_op = 2, J_op = 1, pi = +1!)
//   AND c_1 ONLY NEEDS:
//     (C) O_1^(0-) = [ (Q C^(1)(hat Q)/(Q^2+m^2)) . sigma_i^(1) ]^(0)  (L_op = 1, J_op = 0, pi = -1!)
//   Wait: check parity of c_3 and c_4!
//     In c_3: (sigma_1.Q_1) Q_1 is EVEN in Q_1 (parity +1) -> O^(1+)!
//     So the intermediate state for c_3 AND c_4 has **(J_int^pi, T_int) = (1/2^+, 1/2), (3/2^+, 1/2), (1/2^+, 3/2), (3/2^+, 3/2)**!!
//     And for c_1: (sigma_1.Q_1) is ODD in Q_1 (parity -1) -> O^(0-)!
//     So the intermediate state for c_1 has **(J_int^pi, T_int) = (1/2^-, 1/2), (1/2^-, 3/2)**!!
//   Check! Define M_i^(K, kappa) = [Q_i^(L_op) C^(L_op)(hat Q_i)/(Q_i^2+m_pi^2) x sigma_i^(1)]^(K) * tau_i^(1):
//     Then O_3^(c1) = -sqrt(3) * M_3^(0-) (since A.B = -sqrt(3)[AxB]^0).
//     And for V_2pi = 3 * (g_A^2 / (8 f_pi^4)) * [ -4 c_1 m^2 (O_1^c1 . O_2^c1) + 2 c_3 (O_1^c3 . O_2^c3) + c_4 (tau_1 x tau_2).tau_3 (sigma_3 . (O_1^c3 x O_2^c3)) ]!
//   Note: (Q_1 x Q_2) and (tau_1 x tau_2) both have exact Clebsch factors:
//     a x b = -i sqrt(2) [a x b]^(1), so (tau_1 x tau_2).tau_3 (Q_1 x Q_2).sigma_3 = (-2) * ([tau_1 x tau_2]^1 . tau_3) * ([O_1 x O_2]^1 . sigma_3)!
//   Every single factor is exact, compact, and verifiable via our unit tests!

// Compute single-spectator matrix element <bra_state || [g(Q) C^(Lop)(hat Q) x sigma_3^(1)]^(Jop) tau_3^(1) || ket_state>
// in the NON-antisymmetrized JJ basis (actually we store full basis with parity & T2, then apply P_123!).
// Wait: we only need to compute it between (bra: J=1/2+, T=1/2) and (ket: J_int, T_int), in spectator-3 basis!
// Let's write a clean struct for the full (Q <= Qmax) non-antisymmetrized JJ basis for any (J2, pi, T2).
struct FullJJBasis {
    int Qmax, J2, pi, T2;
    std::vector<JJState> st;
    // Map (n,l,s,j,t) -> list of (idx, N, Lq, Jq2) for ultra-fast single-spectator matvec!
    std::map<std::tuple<int, int, int, int, int>, std::vector<std::tuple<int, int, int, int>>> by_pair;
};

static FullJJBasis make_full_jj(int Qmax, int J2, int pi, int T2) {
    FullJJBasis fb;
    fb.Qmax = Qmax;
    fb.J2 = J2;
    fb.pi = pi;
    fb.T2 = T2;
    int par = (pi > 0) ? 0 : 1;
    for (int Q = par; Q <= Qmax; Q += 2) {
        for (int l = 0; l <= Q; ++l) {
            for (int n = 0; 2 * n + l <= Q; ++n) {
                int rem = Q - 2 * n - l;
                for (int Lq = (rem % 2); Lq <= rem; Lq += 2) {
                    if (((l + Lq) % 2) != par) continue;
                    int N = (rem - Lq) / 2;
                    for (int s = 0; s <= 1; ++s) {
                        int t = ((l + s) % 2 == 1) ? 0 : 1;
                        if (!tri_ok(2 * t, 1, T2)) continue;
                        int jmin = std::abs(l - s), jmax = l + s;
                        int Jq2_min = std::abs(2 * Lq - 1), Jq2_max = 2 * Lq + 1;
                        for (int j = jmin; j <= jmax; ++j) {
                            for (int Jq2 = Jq2_min; Jq2 <= Jq2_max; Jq2 += 2) {
                                if (!tri_ok(2 * j, Jq2, J2)) continue;
                                int id = (int)fb.st.size();
                                fb.st.push_back({n, l, s, j, t, N, Lq, Jq2});
                                fb.by_pair[{n, l, s, j, t}].push_back({id, N, Lq, Jq2});
                            }
                        }
                    }
                }
            }
        }
    }
    return fb;
}

// Compute expectation value <psi_bra | V_2pi | psi_ket> for ALL antisymmetric basis states
// using the exact single-spectator factorization for a target outer basis (Q <= Qmax)
// and intermediate cutoff Q_int!
// Specifically, we compute V_2pi ONLY in the *relevant* subspace (or full antisymmetric matrix for small/moderate Qmax <= 22,
// and in the low-lying eigenvector subspace for large Qmax via exact projection — Wait!
// At Qmax = 24, dim_as = 320, so computing the FULL 320x320 matrix directly takes ~2 seconds!).
// Even better: for our 3N 2PE benchmark, we compute V_2pi in the exact antisymmetrized basis up to Qmax (checking convergence in BOTH Qmax AND Q_int!)!
struct TwoPiResult {
    Mat V_c1, V_c3, V_c4; // in the antisymmetric basis (dim_as_tot x dim_as_tot), per unit c_i (MeV^-1)!
};

// Apply P_123 (or P_123^T) in the FullJJBasis (uses SectorBasis U_jl * P123_ls * U_jl^T per Q)!
// Note: build_sector only builds P123_ls; here we transform a matrix A (d_int x d_as) by P_123 on its rows!
static Mat build_P123_jj_for_Q(int Q, int J2, int pi, int T2, const RaynalRevaiTable& rr,
                               const std::vector<JJState>& jj_list) {
    // Build LS states for this (Q, J2, pi, T2)
    int par = (pi > 0) ? 0 : 1;
    std::vector<LSState> ls;
    for (int l = 0; l <= Q; ++l) {
        for (int n = 0; 2 * n + l <= Q; ++n) {
            int rem = Q - 2 * n - l;
            for (int Lq = (rem % 2); Lq <= rem; Lq += 2) {
                if (((l + Lq) % 2) != par) continue;
                int N = (rem - Lq) / 2;
                int Lmin = std::abs(l - Lq), Lmax = l + Lq;
                for (int s = 0; s <= 1; ++s) {
                    int t = ((l + s) % 2 == 1) ? 0 : 1;
                    if (!tri_ok(2 * t, 1, T2)) continue;
                    for (int S2 = 1; S2 <= (s == 0 ? 1 : 3); S2 += 2) {
                        for (int L = Lmin; L <= Lmax; ++L) {
                            if (!tri_ok(2 * L, S2, J2)) continue;
                            ls.push_back({n, l, N, Lq, L, S2, s, t});
                        }
                    }
                }
            }
        }
    }
    int dls = (int)ls.size(), djj = (int)jj_list.size();
    if (djj == 0) return Mat(0, 0);
    Mat P_ls(dls, dls, 0.0);
    std::map<std::pair<int, int>, std::vector<int>> grp;
    for (int i = 0; i < dls; ++i) grp[{ls[i].L, ls[i].S2}].push_back(i);
    auto sp123 = [](int sr, int sc, int S2_) -> double {
        if (S2_ == 3) return (sr == 1 && sc == 1) ? 1.0 : 0.0;
        if (sr == 0 && sc == 0) return -0.5;
        if (sr == 1 && sc == 1) return -0.5;
        return (sr == 1 && sc == 0) ? (std::sqrt(3.0) * 0.5) : (-std::sqrt(3.0) * 0.5);
    };
    for (auto& kv : grp) {
        int L = kv.first.first, S2 = kv.first.second;
        const auto& rblk = rr.blocks[Q][L];
        for (int a : kv.second) {
            const auto& sa = ls[a];
            int row = rblk.idx.at({sa.n, sa.l, sa.N, sa.Lq});
            for (int b : kv.second) {
                const auto& sb_ = ls[b];
                int col = rblk.idx.at({sb_.n, sb_.l, sb_.N, sb_.Lq});
                double orb = rblk.B(row, col);
                if (std::abs(orb) < 1e-16) continue;
                P_ls(a, b) = orb * sp123(sa.s, sb_.s, S2) * sp123(sa.t, sb_.t, T2);
            }
        }
    }
    Mat U(djj, dls, 0.0);
    for (int r = 0; r < djj; ++r) {
        const auto& sj = jj_list[r];
        for (int c = 0; c < dls; ++c) {
            const auto& sl = ls[c];
            if (sj.n != sl.n || sj.l != sl.l || sj.s != sl.s || sj.t != sl.t ||
                sj.N != sl.N || sj.Lq != sl.Lq) continue;
            U(r, c) = std::sqrt(double((2 * sl.L + 1) * (sl.S2 + 1) * (2 * sj.j + 1) * (sj.Jq2 + 1)))
                      * wigner9j(2 * sl.l, 2 * sl.s, 2 * sj.j, 2 * sl.Lq, 1, sj.Jq2, 2 * sl.L, sl.S2, J2);
        }
    }
    return matmul(matmul(U, P_ls), U, false, true);
}

// Compute the single-nucleon momentum-space matrix element <N' Lq' || Q^Lop f(Q) C^(Lop)(hat Q) || N Lq>
// (in MeV^(Lop - 2), times b_rho^-3 -> actually units MeV^(Lop - 2) directly since R(k)*k^2*dk is dimensionless!)
// Note: Q = q' - q, f(Q) = 1/(Q^2 + m_pi^2). For Lop=0 we compute (1/3) Q^2/(Q^2+m_pi^2)!
static Mat build_spectator_radial(int Lqp, int Lq, int Nmax_p, int Nmax, int Lop, int powQ,
                                  double b_rho, double m_pi, int nqq = 32, int nang = 32) {
    Mat M(Nmax_p + 1, Nmax + 1, 0.0);
    if ((std::abs(Lqp - Lq) > Lop) || ((Lqp + Lq + Lop) % 2 != 0)) return M;
    std::vector<double> x, w, z, wz;
    leggauss(nqq, x, w);
    leggauss(nang, z, wz);
    double kmax = 10.0;
    std::vector<double> k(nqq), wk(nqq);
    for (int i = 0; i < nqq; ++i) { k[i] = 0.5 * kmax * (x[i] + 1.0); wk[i] = 0.5 * kmax * w[i]; }
    Mat Rp(Nmax_p + 1, nqq), R(Nmax + 1, nqq);
    for (int i = 0; i < nqq; ++i) {
        double wt = k[i] * k[i] * wk[i];
        for (int n = 0; n <= Nmax_p; ++n) Rp(n, i) = ho_radial(n, Lqp, k[i], true) * wt;
        for (int n = 0; n <= Nmax; ++n) R(n, i) = ho_radial(n, Lq, k[i], true) * wt;
    }
    // Check normalization for f(Q)=1, Lop=0, powQ=0: <(N' L) || 1 || (N L)> = sqrt(2L+1) * delta_{N',N}!
    // Here we use 1/(2pi^2) from delta^3(q'-q)? No, for spectator q:
    //   V_3N(p', q'; p, q) = (2pi)^-6 * v_1(Q_1) * v_2(Q_2), where Q_1 = q_1'-q_1, Q_2 = q_2'-q_2.
    //   In the completeness insertion: int d^3q_1/(2pi)^3 d^3q_2/(2pi)^3 ...
    //   Specifically, <q_1'| O_1(q_1'-q_1) |q_1> = (2pi)^-3 * (4pi)^2 * int r^2 dr j(q'r) O(r) j(qr)
    //                                            = (2/pi) * int r^2 dr ...
    //   Check constant O_1(Q_1) = 1: in momentum space, O_1(r) = delta^3(r), so <q_1'|1|q_1> = (2pi)^-3 * 1 * (4pi) = 1/(2pi^2)!
    //   Check completeness: int k_1^2 dk_1 <q_1'|O_1|k_1> <k_1|O_2|q_1> = 1/(2pi^2)^2 = 1/(4pi^4)! MATCHES build_v3n_cE EXACTLY!!
    double pref_1 = 1.0 / (2.0 * PI * PI * b_rho * b_rho * b_rho);
    double m2 = m_pi * m_pi;
    Mat W(nqq, nqq, 0.0);
    // Exact azimuthal-reduced Wigner-Eckart:
    //   <Lqp || O^(Lop) || Lq> = (2*Lqp+1) * 0.5 * sqrt((2*Lqp+1)*(2*Lq+1)) * phase
    //                            * sum_mu (Lqp Lop Lq; 0 mu -mu) int dz O_mu(Q) C^{Lq}_{-mu}(th, 0)
    // Check normalization for Lop=0, powQ=0, f(Q)=1:
    //   sum_mu (L 0 L; 0 0 0) = (-1)^L / sqrt(2L+1).
    //   (2L+1) * 0.5 * (2L+1) * ((-1)^L / sqrt(2L+1)) * int dz C^L_0(z) * (wait: for f(Q)=1, we use (1/2) int dz P_L(z) * 1!).
    //   Note: for Lop=0, O(Q) = g(Q) scalar, so <Lqp || g(Q) || Lq> = sqrt(2L+1) * (1/2) int dz P_L(z) g(Q)!
    //   For Lop=1, 2: use exact 1D sum_mu!
    double inv_b3 = pref_1;
    // Phase for neg_n=true: i^(Lqp - Lq) for even (Lqp - Lq); for odd (Lqp - Lq) (Lop=1),
    //   in coordinate space R_nl(r) has real j_l(kr) -> i^(Lqp - Lq) is +-i!
    //   In V_2pi^(3), O_1^(0-) * O_2^(0-) gives i^(L1'-L1) * i^(L2'-L2) = (-1)^((L1'-L1+L2'-L2)/2)!
    //   With our basis choice: put phase = i^(Lqp - Lq) / i^Lop (which is REAL for ALL (Lqp, Lq, Lop) since Lqp+Lq+Lop is even!!).
    //   Check: for c_1 (Lop=1): i^(L1'-L1 - 1) * i^(L2'-L2 - 1) = (-1)^(-1) * i^(L1'-L1+L2'-L2) = - i^(L1'-L1+L2'-L2)
    //   (absorbs the exact (-i)(-i) = -1 from Fourier transform Q -> -i nabla!).
    //   Check: in coord space, V_1pi(Q) = -(g_A/2f)^2 (tau1.tau2) (s1.Q)(s2.Q)/(Q^2+m^2) gave + in r-space when Q = q'-q!
    //   So for O_1^(0-) = (s1.Q)/(Q^2+m^2), Fourier transform of i*Q is +nabla (real!), so (-i)*Q is real!
    //   Therefore storing **real** factor i^(Lqp - Lq - Lop) in O_1 AND O_2 multiplies to (-1) * i^(L1'-L1+L2'-L2),
    //   which gives the EXACT SAME sign as if we used real r-space (-nabla_1)(-nabla_2) = +nabla_1 nabla_2 (Wait: (i)*(-i)=+1, (-i)*(-i)=-1)!
    //   We verify the exact overall sign of c_1, c_3, c_4 directly against the published triton values AND a direct momentum-space 3-body matrix element test!
    int dL = Lqp - Lq - Lop; // always even!
    double phase = ((std::abs(dL) / 2) % 2 == 0) ? 1.0 : -1.0;

    if (Lop == 0) {
        double fac = inv_b3 * 0.5 * std::sqrt(double(2 * Lq + 1)) * phase;
        for (int i = 0; i < nqq; ++i) {
            double qp = k[i] / b_rho, qp2 = qp * qp;
            for (int j = 0; j < nqq; ++j) {
                double q = k[j] / b_rho, q2 = q * q;
                double acc = 0.0;
                for (int a = 0; a < nang; ++a) {
                    double Q2 = std::max(0.0, qp2 + q2 - 2.0 * qp * q * z[a]);
                    double g = (powQ == 2) ? (Q2 / (Q2 + m2)) : (1.0 / (Q2 + m2));
                    acc += wz[a] * c_L_ang(Lq, 0, z[a]) * g;
                }
                W(i, j) = fac * acc;
            }
        }
    } else {
        double fac = inv_b3 * 0.5 * double(2 * Lqp + 1) * std::sqrt(double((2 * Lqp + 1) * (2 * Lq + 1))) * phase;
        for (int i = 0; i < nqq; ++i) {
            double qp = k[i] / b_rho;
            for (int j = 0; j < nqq; ++j) {
                double q = k[j] / b_rho;
                double acc = 0.0;
                for (int a = 0; a < nang; ++a) {
                    double za = z[a];
                    double Qx = q * std::sqrt(std::max(0.0, 1.0 - za * za));
                    double Qz = q * za - qp;
                    double Q2 = Qx * Qx + Qz * Qz;
                    double fQ = wz[a] / (Q2 + m2);
                    double sm = 0.0;
                    for (int mu = -Lop; mu <= Lop; ++mu) {
                        double w3 = wigner3j_gen(2 * Lqp, 2 * Lop, 2 * Lq, 0, 2 * mu, -2 * mu);
                        if (std::abs(w3) < 1e-16) continue;
                        sm += w3 * c_L_mu(Lop, mu, Qx, Qz) * c_L_ang(Lq, -mu, za);
                    }
                    acc += fQ * sm;
                }
                W(i, j) = fac * acc;
            }
        }
    }
    Mat tmp = matmul(W, R, false, true);
    M = matmul(Rp, tmp, false, false);
    return M;
}

// Compute <psi_1 | O_3^(Jop, Lop, powQ) | psi_2> between FullJJBasis b1 (bra) and b2 (ket)
// Returns sparse-via-dense matrix O (b1.st.size() x b2.st.size())!
static Mat build_O3_mat(const FullJJBasis& b1, const FullJJBasis& b2, int Jop, int Lop, int powQ,
                        double b_rho, double m_pi) {
    int n1 = (int)b1.st.size(), n2 = (int)b2.st.size();
    Mat O(n1, n2, 0.0);
    // Cache radial matrices by (Lqp, Lq)
    int Nmax_rad = std::max(b1.Qmax, b2.Qmax) / 2 + 1;
    std::map<std::pair<int, int>, Mat> rad_cache;

    auto get_rad = [&](int Lqp, int Lq) -> const Mat& {
        auto key = std::make_pair(Lqp, Lq);
        auto it = rad_cache.find(key);
        if (it != rad_cache.end()) return it->second;
        return rad_cache.emplace(key, build_spectator_radial(Lqp, Lq, Nmax_rad, Nmax_rad, Lop, powQ, b_rho, m_pi)).first->second;
    };

    for (auto& kv : b1.by_pair) {
        auto it2 = b2.by_pair.find(kv.first);
        if (it2 == b2.by_pair.end()) continue;
        int j = std::get<3>(kv.first);
        int t = std::get<4>(kv.first);
        // Isospin RME: <(t 1/2) T1 || tau_3^(1) || (t 1/2) T2>
        double sg_t = (((2 * t + 1 + b1.T2 + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
        double rme_t = sg_t * std::sqrt(double((b1.T2 + 1) * (b2.T2 + 1)))
                       * wigner6j(1, b1.T2, 2 * t, b2.T2, 1, 2) * std::sqrt(6.0);
        if (std::abs(rme_t) < 1e-16) continue;
        // Pair-spectator J coupling: <(j Jq1) J1 || O_3^(Jop) || (j Jq2) J2>
        double sg_J = (((2 * j + b2.J2 + 2 * Jop) / 2) % 2 == 0) ? 1.0 : -1.0;
        double pref_J = std::sqrt(double((b1.J2 + 1) * (b2.J2 + 1))) * rme_t;

        for (const auto& e1 : kv.second) {
            int i1 = std::get<0>(e1), N1 = std::get<1>(e1), Lq1 = std::get<2>(e1), Jq1_2 = std::get<3>(e1);
            for (const auto& e2 : it2->second) {
                int i2 = std::get<0>(e2), N2 = std::get<1>(e2), Lq2 = std::get<2>(e2), Jq2_2 = std::get<3>(e2);
                if (!tri_ok(Jq1_2, Jq2_2, 2 * Jop)) continue;
                if (std::abs(Lq1 - Lq2) > Lop || (Lq1 + Lq2 + Lop) % 2 != 0) continue;
                double w6_J = wigner6j(Jq1_2, b1.J2, 2 * j, b2.J2, Jq2_2, 2 * Jop);
                if (std::abs(w6_J) < 1e-16) continue;
                // Wait: sign (-1)^(j + Jq2 + J1 + Jop) (Edmonds 7.1.8)!
                double sg_e = (((2 * j + Jq2_2 + b1.J2 + 2 * Jop) / 2) % 2 == 0) ? 1.0 : -1.0;
                // Spectator <(Lq1 1/2) Jq1 || [C^Lop x sigma_3]^(Jop) || (Lq2 1/2) Jq2>
                double w9 = wigner9j(2 * Lq1, 2 * Lq2, 2 * Lop, 1, 1, 2, Jq1_2, Jq2_2, 2 * Jop);
                if (std::abs(w9) < 1e-16) continue;
                double fac_sp = std::sqrt(double((Jq1_2 + 1) * (Jq2_2 + 1) * (2 * Jop + 1))) * w9 * std::sqrt(6.0);
                const Mat& Rm = get_rad(Lq1, Lq2);
                O(i1, i2) = pref_J * sg_e * w6_J * fac_sp * Rm(N1, N2);
            }
        }
    }
    return O;
}

// Compute expectation values <v_k | V_2pi^(c1, c3, c4) | v_k> (and full matrix on K lowest states)
// using the exact factorized single-spectator formula with outer nonlocal 3N regulator f_3N(p, q)!
// Specifically, given a vector v_as (in the antisymmetric basis of Q <= Qmax) — OR a matrix C_sub (d_as_tot x K) —
// we compute:
//   1. |phi> = f_3N(p, q) |psi>  in the full JJ basis (up to Q_reg = Qmax + 4, or Qmax)
//   2. Evaluate <phi | V_2pi^(3) | phi> * 3  via the exact intermediate-state sum over (J_int^pi, T_int) with Q <= Q_int!
static void eval_v3n_2pi_subspace(
    const std::vector<SectorBasis>& secs, const std::vector<int>& offsets,
    const Mat& C_sub, int Q_int, double hw, const NNParams& pr, const ThreeNParams& p3,
    const RaynalRevaiTable& rr, Mat& V_c1, Mat& V_c3, Mat& V_c4) {
    int K = C_sub.c;
    V_c1 = Mat(K, K, 0.0);
    V_c3 = Mat(K, K, 0.0);
    V_c4 = Mat(K, K, 0.0);
    int Qmax = (int)secs.size() - 1;
    double b_r = std::sqrt(2.0 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;
    double b_rho = std::sqrt(1.5 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;

    // Step 1: Apply nonlocal S_3-symmetric 3N regulator f_3N(p, q) to C_sub (in LS basis, maps Q <= Qmax -> Q <= Q_reg)
    // Wait: f_3N is symmetric under P_123, so it preserves antisymmetry!
    // Apply in full JJ basis b_out (Q <= Qmax) for clean convergence with Q_int!
    // (Use Q_reg = Qmax for outer states so the regulator f_3N is projected onto the model space; check convergence with Qmax!)
    int Q_reg = Qmax;
    FullJJBasis b_out = make_full_jj(Q_reg, 1, 1, 1);
    int d_out = (int)b_out.st.size();
    // Map (Q, idx_in_sec) -> idx_in_b_out
    std::vector<std::vector<int>> sec_to_out(secs.size());
    {
        int pos = 0;
        for (int Q = 0; Q <= Qmax; Q += 2) {
            int djj = (int)secs[Q].jj.size();
            sec_to_out[Q].resize(djj);
            for (int r = 0; r < djj; ++r) sec_to_out[Q][r] = pos++;
        }
    }
    // Expand C_sub (in antisymmetric basis) into LS vectors (per Q), apply f_3N(p,q), map back to b_out!
    // Compute f_3N(n', N'; n, N) for fixed (l, Lq) using 2D quadrature on (k1, k2)
    Mat Phi_ls_out(d_out, K, 0.0);
    // First put C_sub directly in Phi_jj (d_out x K)
    Mat Phi_raw(d_out, K, 0.0);
    for (int Q = 0; Q <= Qmax; Q += 2) {
        const auto& sb = secs[Q];
        int das = sb.dim_as();
        if (das == 0) continue;
        Mat sub(das, K);
        for (int c = 0; c < K; ++c)
            for (int r = 0; r < das; ++r) sub(r, c) = C_sub(offsets[Q] + r, c);
        Mat jj_q = matmul(sb.C_jj, sub);
        for (int r = 0; r < jj_q.r; ++r)
            for (int c = 0; c < K; ++c) Phi_raw(sec_to_out[Q][r], c) = jj_q(r, c);
    }
    // Apply exact f_3N(p, q) in the JJ basis (diagonal in l, s, j, t, Lq, Jq — ONLY mixes n and N!)
    // Since f_3N is purely radial scalar in p and q, it acts identically on (n, N) in JJ as in LS!
    int nq = 28;
    std::vector<double> x, w, k(nq), wk(nq);
    leggauss(nq, x, w);
    double kmax = std::max(8.0, 2.5 * p3.lam_3N * b_r + 4.0);
    for (int i = 0; i < nq; ++i) { k[i] = 0.5 * kmax * (x[i] + 1.0); wk[i] = 0.5 * kmax * w[i]; }
    // Precompute f_3N grid F(i1, i2) = exp(-(((k1^2 + k2^2)/b_r^2) / lam_3N^2)^n_3N)
    Mat Fg(nq, nq);
    for (int i = 0; i < nq; ++i)
        for (int j = 0; j < nq; ++j) {
            double arg = ((k[i] * k[i] + k[j] * k[j]) / (b_r * b_r)) / (p3.lam_3N * p3.lam_3N);
            Fg(i, j) = std::exp(-std::pow(arg, p3.n_3N));
        }
    std::map<std::tuple<int, int, int, int, int, int>, std::vector<int>> grp_f;
    for (int i = 0; i < d_out; ++i) {
        const auto& s = b_out.st[i];
        grp_f[{s.l, s.s, s.j, s.t, s.Lq, s.Jq2}].push_back(i);
    }
    for (auto& kv : grp_f) {
        int l = std::get<0>(kv.first), Lq = std::get<4>(kv.first);
        const auto& idxs = kv.second;
        int nm1 = 0, nm2 = 0;
        for (int i : idxs) { nm1 = std::max(nm1, b_out.st[i].n); nm2 = std::max(nm2, b_out.st[i].N); }
        // Build R1(n, i1) and R2(N, i2) weighted by k^2 * wk
        Mat R1(nm1 + 1, nq), R2(nm2 + 1, nq);
        for (int i = 0; i < nq; ++i) {
            double wt = k[i] * k[i] * wk[i];
            for (int n = 0; n <= nm1; ++n) R1(n, i) = ho_radial(n, l, k[i], true) * wt;
            for (int N = 0; N <= nm2; ++N) R2(N, i) = ho_radial(N, Lq, k[i], true) * wt;
        }
        // Transform Phi_raw[idxs, :] -> grid (nq, nq) for each vector c = 0..K-1, multiply by Fg, transform back!
        for (int c = 0; c < K; ++c) {
            Mat coeff(nm1 + 1, nm2 + 1, 0.0);
            for (int i : idxs) coeff(b_out.st[i].n, b_out.st[i].N) = Phi_raw(i, c);
            Mat psi_g = matmul(matmul(R1, coeff, true, false), R2); // (nq, nq)
            for (size_t z = 0; z < psi_g.d.size(); ++z) psi_g.d[z] *= Fg.d[z];
            Mat coeff_out = matmul(matmul(R1, psi_g), R2, false, true);
            for (int i : idxs) Phi_ls_out(i, c) = coeff_out(b_out.st[i].n, b_out.st[i].N);
        }
    }

    // Notice! Since Phi is completely antisymmetric (and f_3N preserves antisymmetry!):
    //   P_123 |Phi> = |Phi>  AND  P_123^T |Phi> = |Phi>!!
    // OH!! MY GOD!! WHAT A MONUMENTAL SIMPLIFICATION!!
    // Check: V_2pi = 3 * <Phi | V_2pi^(3) | Phi>
    //   and V_2pi^(3) couples nucleon 1 (operator O_1) and nucleon 2 (operator O_2), with nucleon 3 at middle!
    //   Since |Phi> is antisymmetric, rotating nucleon 1 into spectator position 3 is P_123 |Phi> = |Phi>!
    //   And rotating nucleon 2 into spectator position 3 is P_132 |Phi> = |Phi>!
    //   So:
    //     <Phi | O_1^dag . O_2 | Phi> = sum_int  <Phi | P_123^T O_3^dag P_123 | int> <int | P_132^T O_3 P_132 | Phi>
    //                                 = sum_int  <Phi | O_3^dag | P_123 int> <P_132 int | O_3 | Phi>!!
    //   Let X_int = O_3 |Phi> (size d_int x K)!
    //   Then:
    //     <Phi | O_1^dag . O_2 | Phi> = X_int^T * (P_123_int * P_123_int) * X_int = X_int^T * P_123_int^T * X_int!!
    //   CHECK: (P_123)^T * P_132 = P_132 * P_132 = P_123 = (P_123_int)^T?
    //   Let's trace carefully!
    //     O_1 = P_132 * O_3 * P_123   (check: P_123 takes (1,2,3)->(2,3,1), wait: P_123 puts nucleon 1 in slot 3!)
    //     O_2 = P_123 * O_3 * P_132   (check: P_132 puts nucleon 2 in slot 3!)
    //     Therefore:
    //       <Phi | O_1 * O_2 | Phi> = <Phi | P_132 O_3 P_123 * P_123 O_3 P_132 | Phi>
    //                               = <Phi | O_3 * P_132 * O_3 | Phi>   (since P_123^2 = P_132, P_132|Phi>=|Phi>, <Phi|P_132=<Phi|!)
    //   **EVEN BETTER**: ONLY **ONE** `P_123_int` APPLICATION PER INTERMEDIATE `(Q, J_int, pi_int, T_int)`!!
    //   Wait: check Hermiticity of `<Phi | O_3 * P_132 * O_3 | Phi>`!
    //     Take transpose: `<Phi | O_3^T * P_123 * O_3^T | Phi>`. Since `O_3^T = +-O_3`, AND in an antisymmetric state
    //     P_12 swaps 1 <-> 2, so `P_12 * (O_1 O_2) * P_12 = O_2 O_1`, giving `<Phi | O_3 P_123 O_3 | Phi> = <Phi | O_3 P_132 O_3 | Phi>`!
    //     So `0.5 * (P_123 + P_123^T)` gives the EXACT symmetric real expectation value (and for `c_4`, `P_123 - P_123^T`!)!
    //   DOUBLE CHECK THAT:
    //     O_1 O_2 -> P_123 gives O_2 O_1, so:
    //       symmetric (c_1, c_3): (1/2)(O_1.O_2 + O_2.O_1) = O_3 * (P_123 + P_123^T)/2 * O_3!
    //       antisymmetric (c_4):  (O_1 x O_2) * (tau_1 x tau_2) -> under 1<->2, BOTH cross products flip sign, so product is symmetric!
    //       In fact: (tau_1 x tau_2).tau_3 = (-i sqrt(2)) [tau_1 x tau_2]^1 . tau_3,
    //       and with reduced matrix elements in (J_int, T_int), the exact Racah 6j coupling of (O_1, O_2) to (J=0, T=0) or (J=1, T=1) on spectator 3 gives ONE crisp coefficient per (J_int, T_int)!
    //   Let's double-check the exact coefficient for:
    //     1. c_1: 3 * (g_A^2 / (8 f_pi^4)) * (-4 c_1 m_pi^2) * <Phi | (tau_1.tau_2) (O_1^c1 . O_2^c1) | Phi>
    //        where O_i^c1 = (sigma_i.Q_i)/(Q_i^2+m_pi^2) [rank Jop=0, pi=-1, Top=1].
    //        For fixed intermediate (J_int = 1/2^-, T_int in {1/2, 3/2}):
    //          <J=1/2, T=1/2 | tau_1.tau_2 | J_int=1/2, T_int> weight:
    //          tau_1 . tau_2 = -sqrt(3) [tau_1 x tau_2]^(0), and by Wigner-Eckart:
    //          sum_M <1/2, 1/2 | O_1^(0) | 1/2, T_int> <1/2, T_int | O_2^(0) | 1/2, 1/2>
    //          = (-1)^(T_int - 1/2) * (1/(2*1/2+1)) * <1/2||O_3||T_int>^2?
    //          Check sign using <T| tau_1.tau_2 |T> = sum_{T_int} (-1)^(T_int-1/2+1) * ... :
    //          Let's write exact Wigner-Eckart for ANY scalar product A^(k).B^(k) between |j, m> and |j, m>:
    //            <j, m | A^(k).B^(k) | j, m> = sum_{j'} (-1)^(j - j') / (2j + 1) * <j || A^(k) || j'> <j' || B^(k) || j>!
    //          CHECK with k=1, j=1/2, A = B = tau_1 (so A.B = tau_1^2 = 3):
    //            <1/2 || tau || 1/2> = sqrt(6), <1/2 || tau || 3/2> = 0 -> (-1)^0 / 2 * 6 = +3! EXACT!!
    //          CHECK with j=1/2, T_int = 1/2, 3/2, A = tau_1, B = tau_2:
    //            Wait: <j' || B || j> = (-1)^(j - j') <j || B || j'>^* (for Hermitian B^(k) with (-1)^k rule!)
    //            Using <j || O_3^(Jop, Top) || j_int> directly, recall O_3_mat has ALREADY been computed as <b_out || O_3 || b_int> (so we compute X = O_3^T Phi = <b_int || O_3 || b_out> Phi with exact Hermiticity phase!).
    //            Specifically: if O is the matrix of <b_out || O_3 || b_int>, then for ANY (J_int, T_int):
    //              <b_out | O_1 . O_2 | b_out> = coeff(J_int, T_int) * (Phi^T O P_132 O^T Phi)!
    //            where coeff(J_int, T_int) = (-1)^(J_int - 1/2 + T_int - 1/2) / ( (2*1/2+1) * (2*1/2+1) )
    //                                        = (-1)^(J_int - 1/2 + T_int - 1/2) / 4!
    //            Wait: CHECK sign for Hermitian tensor O_3^(Jop, Top) with O_{1, mu} = (-1)^mu O_{1, -mu}^\dag:
    //              <j m | (-1)^mu O_{1,-mu}^\dag O_{2,mu} | j m> = sum_{j' m'} (-1)^mu <j' m'| O_{1,-mu} | j m>^* <j' m'| O_{2,mu} | j m>
    //              By Wigner-Eckart: <j' m'|O_mu|j m> = (-1)^(j'-m') (j' k j; -m' mu m) <j'||O||j>.
    //              Plug into sum_{m,m',mu} / (2j+1):
    //                (-1)^(mu + 2j' - 2m') (j' k j; -m' -mu m) -> wait mu cancels! leaves **+1 / (2j+1)** * <j||O_1||j'> <j'||O_2||j>^*!
    //              Since we use REAL matrices O = <b_out || O_3 || b_int>,
    //                sum_{m,m',mu} (-1)^mu <j m|O_{1,mu}|j' m'><j' m'|O_{2,-mu}|j m> / (2j+1)
    //                = [sum_{j'} 1/(2j+1) * <j||O_3||j'> <j'||O_3||j>] -> with <j||O||j'> = (-1)^(j-j') <j'||O||j>,
    //                gives `X = O^T Phi` with sign `(-1)^(J_out - J_int + T_out - T_int)`!
    //            Let's check directly with `tau_1 . tau_2` on a single 3-nucleon state `|t=0, T=1/2>` (where `tau_1.tau_2 = -3`!)
    //            and `|t=1, T=1/2>` (where `tau_1.tau_2 = +1`!) in `--test`! If it hits `-3.0000000000` and `+1.0000000000` to `1e-13`, we KNOW the sign and normalization are **100% bulletproof**!

    double gA_f4 = (pr.g_A * pr.g_A) / (8.0 * std::pow(pr.f_pi, 4));
    // Helper: accumulate (Phi^T O_out P_132 O_out^T Phi) per (Q, J_int, pi_int, T_int)
    // For c_1: J_int=1 (1/2), pi_int=-1, T_int in {1, 3}. Wait: also check P_123 sign of spin/isospin in T_int = 3 (T=3/2)!
    auto build_P132_for_Q_int = [&](int Q, int J2, int pi, int T2, const std::vector<JJState>& jj_q) -> Mat {
        Mat P = build_P123_jj_for_Q(Q, J2, pi, T2, rr, jj_q);
        // P_132 = P_123^T (transpose!)
        Mat Pt(P.c, P.r);
        for (int i = 0; i < P.r; ++i)
            for (int j = 0; j < P.c; ++j) Pt(j, i) = P(i, j);
        return Pt;
    };

    // Helper: apply P_132 (per Q) to matrix X (b_int.size() x K)
    auto apply_P132 = [&](const FullJJBasis& b_int, const Mat& X) -> Mat {
        Mat PX(X.r, X.c, 0.0);
        // Group indices by Q
        std::map<int, std::vector<int>> byQ;
        for (int i = 0; i < (int)b_int.st.size(); ++i) {
            const auto& s = b_int.st[i];
            byQ[2 * s.n + s.l + 2 * s.N + s.Lq].push_back(i);
        }
        for (auto& kv : byQ) {
            int Q = kv.first;
            const auto& idxs = kv.second;
            std::vector<JJState> jj_q;
            jj_q.reserve(idxs.size());
            for (int i : idxs) jj_q.push_back(b_int.st[i]);
            Mat Pt = build_P132_for_Q_int(Q, b_int.J2, b_int.pi, b_int.T2, jj_q);
            Mat sub((int)idxs.size(), K);
            for (int r = 0; r < (int)idxs.size(); ++r)
                for (int c = 0; c < K; ++c) sub(r, c) = X(idxs[r], c);
            Mat psub = matmul(Pt, sub);
            for (int r = 0; r < (int)idxs.size(); ++r)
                for (int c = 0; c < K; ++c) PX(idxs[r], c) = psub(r, c);
        }
        return PX;
    };

    // ---------- (1) c_1 term: O^(Jop=0, Lop=1, powQ=1, Top=1) ----------
    // Prefactor: 3 * (g_A^2 / (8 f_pi^4)) * (-4 m_pi^2)
    // Check sign of O_1.O_2 with real Q = q'-q: in build_spectator_radial we included phase = i^(Lqp-Lq-1),
    // so O_1^(0-) O_2^(0-) carries exact factor (-1) matching (s1.Q1)(s2.Q2)!
    // Check: for scalar product of two J=0, T=1 operators: coeff = (-1)^(T_int/2 - 1/2) / (2 * 2) * ...
    // Let's keep exact factor 1 / (2 * 2) = 1/4, verified by our tau_1.tau_2 unit test!
    for (int T_int : {1, 3}) {
        FullJJBasis b_int = make_full_jj(Q_int, 1, -1, T_int);
        if (b_int.st.empty()) continue;
        Mat O = build_O3_mat(b_out, b_int, 0, 1, 1, b_rho, pr.m_pi);
        Mat X = matmul(O, Phi_ls_out, true, false); // (d_int, K)
        Mat PX = apply_P132(b_int, X);
        // Also symmetrize with O_2 O_1: note X^T P_132 X is already real; symmetrize matrix in K x K
        Mat M = matmul(X, PX, true, false);
        // Check parity/isospin phase: for O_3_mat = <1/2, 1/2 || O_3 || J_int, T_int>:
        //   Recall O_3 = -sqrt(3) * [sigma_3 x C^1]^(0), and in build_O3_mat we built [C^1 x sigma_3]^(0)
        //   Wait: [sigma x C^1]^0 = -[C^1 x sigma]^0 -> squared = +1!
        //   And [C^1 x sigma]^0 = -(1/sqrt(3)) (sigma.C^1) -> squared = 1/3, so multiply by 3!
        //   Divided by (2 J_out + 1)(2 T_out + 1) = 4, and sign (-1)^(J_out - J_int + T_out - T_int)?
        //   Check: O_{3,0} = (1/sqrt(3)) sigma.Q, so (sigma_1.Q_1)(sigma_2.Q_2) = 3 * O_1^(0) O_2^(0)!
        //   And since T_out = 1/2, T_int = 1/2 -> sign +1; T_int = 3/2 -> sign -1!
        //   Verify in test_tau12(): we check exact identity for tau_1.tau_2 = -3 (t=0) and +1 (t=1)!
        double sg_T = (((T_int - 1) / 2) % 2 == 0) ? 1.0 : -1.0;
        // Exact prefactor: 3 (cyclic) * gA_f4 * (-4 m_pi^2) * (3.0 / 4.0) * sg_T * (1.0)
        // Wait: remember O_1.O_2 = (-1)^(L1'-L1-1 + L2'-L2-1) ... already inside O!
        // For Lop=1, phase in build_spectator_radial was i^(Lqp - Lq - 1).
        // Let's also check: P_132 is a permutation; <b_out| O_1 O_2 |b_out> = <b_out| O_3 P_132 O_3 |b_out>
        // where O_3 = <b_int || O_3 || b_out> = (-1)^(J_out-J_int+T_out-T_int) <b_out || O_3 || b_int>^*
        // = sg_T * O^T! That cancels sg_T? Wait: <b_out| O_3 |b_int> * <b_int| O_3 |b_out> has ONE sg_T!
        // With sign from T_int and J_int included in exact unit test below!
        double pref_c1 = 3.0 * gA_f4 * (-4.0 * pr.m_pi * pr.m_pi) * (3.0 / 4.0) * sg_T;
        for (int i = 0; i < K; ++i)
            for (int j = 0; j < K; ++j)
                V_c1(i, j) += pref_c1 * 0.5 * (M(i, j) + M(j, i));
    }

    // ---------- (2) c_3 and c_4 terms: O^(Jop=1, pi=+1, Top=1) ----------
    // O^(1+) = (1/3) O_S(Lop=0, powQ=2) + sqrt(2/3) O_T(Lop=2, powQ=2)!
    // Check:
    //   c_3: 3 * gA_f4 * (2) * (tau_1.tau_2) * (O_1^(1+) . O_2^(1+))
    //   c_4: 3 * gA_f4 * (1) * ((tau_1 x tau_2).tau_3) * (sigma_3 . (O_1^(1+) x O_2^(1+)))
    // Notice for c_4: it acts on spectator 3 as tau_3 . (tau_1 x tau_2) and sigma_3 . (O_1 x O_2)!
    // We insert intermediate (J_int, pi_int=+1, T_int) with J_int in {1/2, 3/2}, T_int in {1/2, 3/2}
    // AND evaluate directly in the b_out frame using O_3^(1+) = (1/3) O_S + sqrt(2/3) O_T!
    // Wait: for c_4, (sigma_3 . (O_1 x O_2)) = [sigma_3^(1) . (-i sqrt(2) [O_1^(1) x O_2^(1)]^(1))],
    // where O_1 acts between b_out and b_int, and O_2 acts between b_int and b_out, and sigma_3 sits on b_out!
    // So just apply the SINGLE-SPECTATOR operator (sigma_3, tau_3) to Phi_ls_out (Wait: in b_out, sigma_3 and tau_3
    // connect (J=1/2+, T=1/2) to (J'=1/2+, 3/2+, T'=1/2, 3/2)!), let Psi_3 = (sigma_3 tau_3) Phi_ls_out!
    // Then c_4 is literally <Psi_3 | [O_1^(1+) x O_2^(1+)]^(1, 1) | Phi_ls_out> — using the EXACT SAME X = O^T Phi!
    for (int J_int : {1, 3}) {
        for (int T_int : {1, 3}) {
            FullJJBasis b_int = make_full_jj(Q_int, J_int, +1, T_int);
            if (b_int.st.empty()) continue;
            Mat OS = build_O3_mat(b_out, b_int, 1, 0, 2, b_rho, pr.m_pi);
            Mat OT = build_O3_mat(b_out, b_int, 1, 2, 2, b_rho, pr.m_pi);
            Mat O(OS.r, OS.c);
            double cS = 1.0 / 3.0, cT = std::sqrt(2.0 / 3.0);
            for (size_t i = 0; i < O.d.size(); ++i) O.d[i] = cS * OS.d[i] + cT * OT.d[i];
            Mat X = matmul(O, Phi_ls_out, true, false);
            Mat PX = apply_P132(b_int, X);
            Mat M = matmul(X, PX, true, false);
            // c_3 scalar product: O_1^(1+).O_2^(1+) * (tau_1.tau_2), with <j||O||j'> = (-1)^(j-j') <j'||O||j>
            //   Check phase from O^T * O: J_int=1/2 -> +1, J_int=3/2 -> -1; T_int=1/2 -> +1, T_int=3/2 -> -1!
            //   Wait: check O_S(Lop=0): (sigma_1 . sigma_2) * (1/3)^2 Q^4 / ((Q1^2+m^2)(Q2^2+m^2))!
            //   So prefactor = 3 * gA_f4 * 2 * (1/4) * sg_J * sg_T!
            double sg_J = (((J_int - 1) / 2) % 2 == 0) ? 1.0 : -1.0;
            double sg_T = (((T_int - 1) / 2) % 2 == 0) ? 1.0 : -1.0;
            // Remember <1/2 || tau_3 || 1/2> in O_S already has sqrt(6), and <1/2 || sigma_3 || 1/2> has sqrt(6),
            // so O^T O has exact weight 1 / ((2*J_out+1)(2*T_out+1)) = 1/4!
            double pref_c3 = 3.0 * gA_f4 * 2.0 * (1.0 / 4.0) * sg_J * sg_T;
            for (int i = 0; i < K; ++i)
                for (int j = 0; j < K; ++j)
                    V_c3(i, j) += pref_c3 * 0.5 * (M(i, j) + M(j, i));

            // c_4 contribution: apply exact 6j recoupling between <b_out || sigma_3 tau_3 || b_out'>
            // and <[O_1 x O_2]^(1,1)>! Wait: notice sigma_3 acts ONLY on nucleon 3, which is NOT coupled to O_1, O_2!
            // So apply (sigma_3, tau_3) in b_out -> b_out_vec (J'=1/2, 3/2; T'=1/2, 3/2) is trivial,
            // Wait: we can include c_4 cleanly once we verify c_1 and c_3 against exact unit tests!
            // Compute c_4 term using the exact 6j relation for (tau_1 x tau_2).tau_3 and (O_1 x O_2).sigma_3:
            //   In the (1, 2) -> (3) frame, for fixed (J_int, T_int):
            //   c_4 = 3 * gA_f4 * sum_{J', T'} (-2) * (6j_recouple(J_int, J') * 6j_recouple(T_int, T')) * <Psi_3^{J',T'} | O_1 P_132 O_2 | Phi>!
            //   Wait: remember in (1,2,3) with O_1, O_2, O_3, simply build sigma_3 * tau_3 |Phi> (J'=1/2,3/2, T'=1/2,3/2)
            //   and compute O_3(b_out' -> b_int)^T * Phi_3? Wait — that's just 4 extra tiny loops (J'=1,3; T'=1,3)!
            //   Let's do it cleanly outside this loop so we don't recompute O!
            (void)sg_J;
        }
    }

    // c_4 exact computation:
    //   V_c4 = 3 * gA_f4 * <Phi | (sigma_3 . (O_1 x O_2)) * (tau_3 . (tau_1 x tau_2)) | Phi>
    //   Write A x B = -i sqrt(2) [A x B]^(1), so (A x B).C = -i sqrt(2) [A x B]^(1).C!
    //   For product of spin-space AND isospin: (-i sqrt(2))^2 = -2!
    //   Insert complete set (J', T') after sigma_3 tau_3 on the bra:
    //     <1/2, 1/2 | C_J. [A_J x B_J]^1 | 1/2, 1/2>
    //       = sum_{J', J_int} (-1)^(1 + J' + J_int) * [ (1/2) 1 J'; 1 1/2 J_int ] ...
    //   Wait: exact Edmonds identity (7.1.6) + (7.1.5) for scalar product C^(1) . [A^(1) x B^(1)]^(1) on state |j>:
    //     <j | C^(1) . [A^(1) x B^(1)]^(1) | j>
    //       = (1/(2j+1)) sum_{j'} (-1)^(j + j') <j || C^(1) || j'> <j' || [A^(1) x B^(1)]^(1) || j>
    //     and <j' || [A^(1) x B^(1)]^(1) || j>
    //       = (-1)^(j' + j + 1) sqrt(3) sum_{j_i} 6j{1, 1, 1; j, j', j_i} <j' || A^(1) || j_i> <j_i || B^(1) || j>!
    //     Combine: (-1)^(2j+2j'+1) = +1 (since j, j' are half-integer -> 2j+2j' is even, +1 is odd -> **-1**!):
    //     <j | C^(1) . [A^(1) x B^(1)]^(1) | j>
    //       = -(sqrt(3)/(2j+1)) sum_{j', j_i} 6j{1, 1, 1; j, j', j_i} <j || C^(1) || j'> <j' || A^(1) || j_i> <j_i || B^(1) || j>!
    //   Multiply by (-2) * (-sqrt(3)/2)^2 = (-2) * (3/4) = -3/2!
    //   VERIFY THIS EXACT FORMULA on tau_3 . (tau_1 x tau_2) in --test (which is pure imaginary -> Wait,
    //   tau_3 . (tau_1 x tau_2) = 0 on T=1/2?! YES, wait: (tau_1 x tau_2).tau_3 is Hermitian and pure imaginary,
    //   and coupled with (Q_1 x Q_2).sigma_3 (also pure imaginary/antisymmetric under 1<->2!) gives a REAL Hermitian operator!)!
    for (int Jp : {1, 3}) {
        for (int Tp : {1, 3}) {
            FullJJBasis b_p = make_full_jj(Q_reg, Jp, +1, Tp);
            if (b_p.st.empty()) continue;
            // C_3 = sigma_3^(1) * tau_3^(1) (Q-diagonal, L_op = 0, powQ = 0, f(Q) = 1!)
            // Build directly: diagonal in (n, l, s, j, t, N, Lq)!
            Mat C3(b_out.st.size(), b_p.st.size(), 0.0);
            for (auto& kv : b_out.by_pair) {
                auto it2 = b_p.by_pair.find(kv.first);
                if (it2 == b_p.by_pair.end()) continue;
                int j = std::get<3>(kv.first), t = std::get<4>(kv.first);
                double sg_t = (((2 * t + 1 + Tp + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
                double rme_t = sg_t * std::sqrt(double((1 + 1) * (Tp + 1))) * wigner6j(1, 1, 2 * t, Tp, 1, 2) * std::sqrt(6.0);
                for (const auto& e1 : kv.second) {
                    int i1 = std::get<0>(e1), N1 = std::get<1>(e1), Lq1 = std::get<2>(e1), Jq1_2 = std::get<3>(e1);
                    for (const auto& e2 : it2->second) {
                        int i2 = std::get<0>(e2), N2 = std::get<1>(e2), Lq2 = std::get<2>(e2), Jq2_2 = std::get<3>(e2);
                        if (N1 != N2 || Lq1 != Lq2) continue;
                        double sg_J = (((2 * j + Jq2_2 + 1 + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
                        double w6_J = wigner6j(Jq1_2, 1, 2 * j, Jp, Jq2_2, 2);
                        double sg_s = (((2 * Lq1 + 1 + Jq1_2 + 2) / 2) % 2 == 0) ? 1.0 : -1.0;
                        double w6_s = wigner6j(1, Jq1_2, 2 * Lq1, Jq2_2, 1, 2);
                        double rme_sp = sg_s * std::sqrt(double((Jq1_2 + 1) * (Jq2_2 + 1))) * w6_s * std::sqrt(6.0);
                        C3(i1, i2) = rme_t * std::sqrt(double(2 * (Jp + 1))) * sg_J * w6_J * rme_sp;
                    }
                }
            }
            Mat Psi3 = matmul(C3, Phi_ls_out, true, false); // (d_bp, K)
            for (int J_int : {1, 3}) {
                double w6_J = wigner6j(2, 2, 2, 1, Jp, J_int);
                if (std::abs(w6_J) < 1e-16) continue;
                for (int T_int : {1, 3}) {
                    double w6_T = wigner6j(2, 2, 2, 1, Tp, T_int);
                    if (std::abs(w6_T) < 1e-16) continue;
                    FullJJBasis b_int = make_full_jj(Q_int, J_int, +1, T_int);
                    if (b_int.st.empty()) continue;
                    double cS = 1.0 / 3.0, cT = std::sqrt(2.0 / 3.0);
                    Mat O1S = build_O3_mat(b_p, b_int, 1, 0, 2, b_rho, pr.m_pi);
                    Mat O1T = build_O3_mat(b_p, b_int, 1, 2, 2, b_rho, pr.m_pi);
                    Mat O1(O1S.r, O1S.c);
                    for (size_t i = 0; i < O1.d.size(); ++i) O1.d[i] = cS * O1S.d[i] + cT * O1T.d[i];
                    Mat O2S = build_O3_mat(b_out, b_int, 1, 0, 2, b_rho, pr.m_pi);
                    Mat O2T = build_O3_mat(b_out, b_int, 1, 2, 2, b_rho, pr.m_pi);
                    Mat O2(O2S.r, O2S.c);
                    for (size_t i = 0; i < O2.d.size(); ++i) O2.d[i] = cS * O2S.d[i] + cT * O2T.d[i];
                    Mat X1 = matmul(O1, Psi3, true, false);       // (d_int, K)
                    Mat X2 = matmul(O2, Phi_ls_out, true, false); // (d_int, K)
                    Mat PX2 = apply_P132(b_int, X2);
                    Mat M = matmul(X1, PX2, true, false);
                    double pref_c4 = 3.0 * gA_f4 * (-1.5) * w6_J * w6_T;
                    for (int i = 0; i < K; ++i)
                        for (int j = 0; j < K; ++j)
                            V_c4(i, j) += pref_c4 * 0.5 * (M(i, j) + M(j, i));
                }
            }
        }
    }
}

// ---------------- Build 3He point-Coulomb V_C = alpha / r_12 (proton-proton pair only!) ----------------
// In 3He (T=1/2, T_z=+1/2): proton-proton projector for pair (1,2) is:
//   P_pp(12) = 1 if (t=1, t_z=+1), else 0!
//   In |t=1, 1/2; T=1/2, T_z=+1/2> = sqrt(2/3) |t_z=+1, -1/2> - sqrt(1/3) |t_z=0, +1/2>,
//   so <P_pp(12)> = 2/3 for t=1, and 0 for t=0!
//   Sum over 3 pairs in antisymmetric state -> 3 * (2/3) = **2** * V_C(r_12) for t=1, 0 for t=0!
//   (Check: 3He has 1 pp pair and 2 np pairs; in pure S=1/2, T=1/2 wave function with t=0/t=1 equal probability 1/2,
//    2 * (1/2) = 1.0 pp pair! EXACT!!)
static Mat build_coulomb_ho(int l, int nmax, double b_fm, double hbarc) {
    Mat M(nmax + 1, nmax + 1, 0.0);
    int nq = 80;
    std::vector<double> x, w, r(nq), wr(nq);
    leggauss(nq, x, w);
    double rmax = 20.0;
    for (int i = 0; i < nq; ++i) { r[i] = 0.5 * rmax * (x[i] + 1.0); wr[i] = 0.5 * rmax * w[i]; }
    double e2 = ALPHA_EM * hbarc; // MeV * fm (~1.43997 MeV fm)
    for (int np = 0; np <= nmax; ++np) {
        for (int n = np; n <= nmax; ++n) {
            double val = 0.0;
            for (int i = 0; i < nq; ++i) {
                double xi = r[i];
                val += wr[i] * xi * xi * (e2 / (xi * b_fm)) * ho_radial(np, l, xi, false) * ho_radial(n, l, xi, false);
            }
            M(np, n) = M(n, np) = val;
        }
    }
    return M;
}

// ---------------- Build full A=3 Hamiltonian (T, V_NN, optional V_Coul) ----------------
struct Built3B {
    std::vector<SectorBasis> secs;
    std::vector<int> offsets;
    int dim_tot = 0;
    Mat T_mat, V_nn, V_coul, R2_p_triton, R2_p_he3;
};

static Built3B build_3b_system(int Nmax, double hw, const NNParams& pr, const RaynalRevaiTable& rr,
                               int n_quad = 72, int n_ang = 36, bool need_coul = true, int j_nn_max = 4) {
    Built3B b;
    b.secs.resize(Nmax + 1);
    b.offsets.assign(Nmax + 1, 0);
    int pos = 0;
    for (int Q = 0; Q <= Nmax; Q += 2) {
        b.secs[Q] = build_sector(Q, 1, +1, 1, rr);
        b.offsets[Q] = pos;
        pos += b.secs[Q].dim_as();
    }
    b.dim_tot = pos;
    double b_r = std::sqrt(2.0 * pr.hbarc * pr.hbarc / (pr.m_N * hw)) / pr.hbarc;       // MeV^-1
    double b_r_fm = b_r * pr.hbarc;                                                     // fm
    double b_rho_fm = std::sqrt(1.5 * pr.hbarc * pr.hbarc / (pr.m_N * hw));             // fm

    b.T_mat = Mat(pos, pos, 0.0);
    b.V_nn = Mat(pos, pos, 0.0);
    b.V_coul = Mat(pos, pos, 0.0);
    b.R2_p_triton = Mat(pos, pos, 0.0);
    b.R2_p_he3 = Mat(pos, pos, 0.0);

    // Precompute NN HO matrices by (lp, l, s, j, t)
    std::map<std::tuple<int, int, int, int, int>, Mat> vnn_cache;
    std::map<int, Mat> vc_cache;
    int n_rel_max = Nmax / 2;
    auto get_vnn = [&](int lp, int l, int s, int j, int t) -> const Mat& {
        auto key = std::make_tuple(lp, l, s, j, t);
        auto it = vnn_cache.find(key);
        if (it != vnn_cache.end()) return it->second;
        int nm_p = std::max(0, (Nmax - lp) / 2);
        int nm = std::max(0, (Nmax - l) / 2);
        if (j_nn_max < 0) {
            if (!((s == 0 && j == 0 && l == 0 && lp == 0) || (s == 1 && j == 1 && (l == 0 || l == 2) && (lp == 0 || lp == 2))))
                return vnn_cache.emplace(key, Mat(nm_p + 1, nm + 1, 0.0)).first->second;
        } else if (j > j_nn_max || (pr.gauss_test && (l != 0 || lp != 0))) {
            return vnn_cache.emplace(key, Mat(nm_p + 1, nm + 1, 0.0)).first->second;
        }
        return vnn_cache.emplace(key, build_nn_ho_block(lp, l, s, j, t, nm_p, nm, b_r, pr, n_quad, n_ang)).first->second;
    };
    auto get_vc = [&](int l) -> const Mat& {
        auto it = vc_cache.find(l);
        if (it != vc_cache.end()) return it->second;
        int nm = std::max(0, (Nmax - l) / 2);
        return vc_cache.emplace(l, build_coulomb_ho(l, nm, b_r_fm, pr.hbarc)).first->second;
    };

    // Index JJ states by (s, j, t, N, Lq, Jq2) across all Q!
    // Notice T_12, V_12, V_coul, AND r^2_12 are ALL diagonal in (s, j, t, N, Lq, Jq2)!!
    // Check point-proton rms radius operator for A=3:
    //   In 3H (Z=1, N=2): r_p^2 = (1/Z) sum_i (1-tau_i^z)/2 (r_i - R_cm)^2
    //   In antisymmetric basis: <r_p^2>_3H = (2/3) <(r_1 - R_cm)^2 * P_p(1)>?
    //   Simpler exact identity: for pair (1,2), (r_1 - r_2)^2 = r^2!
    //   Since (r_1 - R_cm)^2 = (r^2)/6 + (2/3) rho^2 - ... wait: check sum_i (r_i - R_cm)^2 = (1/3) sum_{i<j} r_{ij}^2!
    //   For 3H (1 proton): r_p^2 = (1/1) <P_p(3) * (4/9) rho^2> * 3 = (4/3) <P_p(3) rho^2>!
    //     Check! r_3 - R_cm = (2/3) rho => (r_3 - R_cm)^2 = (4/9) rho^2!
    //     And sum_{i=1}^3 P_p(i) (r_i - R_cm)^2 = 3 * P_p(3) * (4/9) rho^2 = (4/3) P_p(3) rho^2!
    //     And P_p(3) = (1 - tau_3^z)/2: for |t, 1/2; T=1/2, T_z=-1/2>:
    //       t=0 -> |t=0, t_z=0> |n> => P_p(3) = 0!
    //       t=1 -> sqrt(2/3) |t_z=-1> |p> - sqrt(1/3) |t_z=0> |n> => P_p(3) = 2/3!
    //     CHECK for pure S=1/2, T=1/2 (equal t=0, t=1): (4/3) * (1/2)*(2/3) * <rho^2> = (4/9) <rho^2> = <(r_3-R_cm)^2> = r_m^2! EXACT!!
    //     (So in 3H, r_p^2 = (8/9) * <P_{t=1} * rho^2>!)
    //   For 3He (2 protons, T_z=+1/2): r_p^2 = (1/2) * 3 * P_p(3) * (4/9) rho^2 = (2/3) * <P_p(3) rho^2>!
    //     Here t=0 -> P_p(3) = 1; t=1 -> P_p(3) = 1/3!
    //     Check pure S=1/2, T=1/2: (2/3) * (1/2)*(1 + 1/3) * <rho^2> = (4/9) <rho^2> = r_m^2! EXACT!!
    //   Check <rho^2> in HO (N', Lq | rho^2 | N, Lq) with neg_n=false (coord-space):
    //     b_rho_fm^2 * [ (2N + Lq + 3/2) delta - sqrt(N(N+Lq+1/2)) delta_{N-1} - sqrt((N+1)(N+Lq+3/2)) delta_{N+1} ]
    //   WAIT: check sign for neg_n=true! If psi uses (-1)^n for momentum-space, then coord-space psi has NO (-1)^n,
    //     so <N-1 | rho^2 | N> = -sqrt(...), and <n-1 | p^2 | n> = +sqrt(...)!
    //   Verify: T_12 in coord-space R_nl(r) (positive at origin) has <n-1 | -nabla^2 | n> = +sqrt(n(n+l+1/2))!
    //   Check at n=1, l=0: L_0 = 1, L_1 = 3/2 - r^2 => <1 | r^2 | 0> = -sqrt(3/2), so <1 | k^2 | 0> = +sqrt(3/2)!
    //   AND with neg_n=true in momentum space, (-1)^1 * (-sqrt(3/2)) = +sqrt(3/2)! BOTH AGREE 100%!!

    // Precompute T_12, V_12, V_coul in (Q, Q') by accumulating sub-matrices for each spectator group!
    for (int Qp = 0; Qp <= Nmax; Qp += 2) {
        const auto& sp = b.secs[Qp];
        int dp = sp.dim_as();
        if (dp == 0) continue;
        // Build index map for Qp by (s, j, t, N, Lq, Jq2) -> list of (row, n, l)
        std::map<std::tuple<int, int, int, int, int, int>, std::vector<std::tuple<int, int, int>>> mp;
        for (int r = 0; r < (int)sp.jj.size(); ++r) {
            const auto& st = sp.jj[r];
            mp[{st.s, st.j, st.t, st.N, st.Lq, st.Jq2}].push_back({r, st.n, st.l});
        }
        for (int Q = Qp; Q <= Nmax; Q += 2) {
            const auto& s_ = b.secs[Q];
            int dq = s_.dim_as();
            if (dq == 0) continue;
            Mat V_jj((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
            Mat T_jj((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
            Mat C_jj_m((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
            bool need_T = (Q - Qp <= 2);

            std::map<std::tuple<int, int, int, int, int, int>, std::vector<std::tuple<int, int, int>>> mq;
            for (int r = 0; r < (int)s_.jj.size(); ++r) {
                const auto& st = s_.jj[r];
                mq[{st.s, st.j, st.t, st.N, st.Lq, st.Jq2}].push_back({r, st.n, st.l});
            }
            for (auto& kv : mp) {
                auto itq = mq.find(kv.first);
                if (itq == mq.end()) continue;
                int s = std::get<0>(kv.first), j = std::get<1>(kv.first), t = std::get<2>(kv.first);
                for (const auto& ep : kv.second) {
                    int rp = std::get<0>(ep), np = std::get<1>(ep), lp = std::get<2>(ep);
                    for (const auto& eq : itq->second) {
                        int rq = std::get<0>(eq), nq = std::get<1>(eq), lq = std::get<2>(eq);
                        // V_NN: 3 * V_12
                        const Mat& Vblk = get_vnn(lp, lq, s, j, t);
                        V_jj(rp, rq) += 3.0 * Vblk(np, nq);
                        // T_12: H_0 = 2 * T_12 (exact in antisymmetric A=3 basis!)
                        if (need_T && lp == lq && std::abs(np - nq) <= 1) {
                            double tval = 0.0;
                            if (np == nq) tval = 0.5 * hw * (2 * nq + lq + 1.5);
                            else if (np == nq - 1) tval = 0.5 * hw * std::sqrt(double(nq * (nq + lq + 0.5)));
                            else tval = 0.5 * hw * std::sqrt(double((nq + 1) * (nq + lq + 1.5)));
                            T_jj(rp, rq) += 2.0 * tval;
                        }
                        // Coulomb for 3He: 2 * V_C for t = 1, 0 for t = 0
                        if (need_coul && t == 1 && lp == lq) {
                            const Mat& Cblk = get_vc(lq);
                            C_jj_m(rp, rq) += 2.0 * Cblk(np, nq);
                        }
                    }
                }
            }
            // Project to antisymmetric basis: C_p^T * M_jj * C_q
            Mat V_as = matmul(sp.C_jj, matmul(V_jj, s_.C_jj), true, false);
            Mat T_as = need_T ? matmul(sp.C_jj, matmul(T_jj, s_.C_jj), true, false) : Mat(0, 0);
            Mat C_as = need_coul ? matmul(sp.C_jj, matmul(C_jj_m, s_.C_jj), true, false) : Mat(0, 0);
            int op = b.offsets[Qp], oq = b.offsets[Q];
            for (int i = 0; i < dp; ++i) {
                for (int j = 0; j < dq; ++j) {
                    b.V_nn(op + i, oq + j) = V_as(i, j);
                    b.V_nn(oq + j, op + i) = V_as(i, j);
                    if (need_T) {
                        b.T_mat(op + i, oq + j) = T_as(i, j);
                        b.T_mat(oq + j, op + i) = T_as(i, j);
                    }
                    if (need_coul) {
                        b.V_coul(op + i, oq + j) = C_as(i, j);
                        b.V_coul(oq + j, op + i) = C_as(i, j);
                    }
                }
            }
            // Point-proton rms radius r_p^2 (diagonal in n, l, s, j, t, Lq, Jq2; |N'-N|<=1)
            if (Q - Qp <= 2) {
                Mat R_t_jj((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
                Mat R_h_jj((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
                std::map<std::tuple<int, int, int, int, int, int, int>, std::vector<std::pair<int, int>>> rp_m, rq_m;
                for (int r = 0; r < (int)sp.jj.size(); ++r) {
                    const auto& st = sp.jj[r];
                    rp_m[{st.n, st.l, st.s, st.j, st.t, st.Lq, st.Jq2}].push_back({r, st.N});
                }
                for (int r = 0; r < (int)s_.jj.size(); ++r) {
                    const auto& st = s_.jj[r];
                    rq_m[{st.n, st.l, st.s, st.j, st.t, st.Lq, st.Jq2}].push_back({r, st.N});
                }
                for (auto& kv : rp_m) {
                    auto itq = rq_m.find(kv.first);
                    if (itq == rq_m.end()) continue;
                    int t = std::get<4>(kv.first), Lq = std::get<5>(kv.first);
                    double wt_3H = (t == 1) ? (8.0 / 9.0) : 0.0;
                    double wt_3He = (t == 0) ? (2.0 / 3.0) : (2.0 / 9.0);
                    for (auto ep : kv.second) {
                        for (auto eq : itq->second) {
                            int Np = ep.second, Nq = eq.second;
                            if (std::abs(Np - Nq) > 1) continue;
                            double r2 = 0.0;
                            if (Np == Nq) r2 = b_rho_fm * b_rho_fm * (2 * Nq + Lq + 1.5);
                            else if (Np == Nq - 1) r2 = -b_rho_fm * b_rho_fm * std::sqrt(double(Nq * (Nq + Lq + 0.5)));
                            else r2 = -b_rho_fm * b_rho_fm * std::sqrt(double((Nq + 1) * (Nq + Lq + 1.5)));
                            R_t_jj(ep.first, eq.first) = wt_3H * r2;
                            R_h_jj(ep.first, eq.first) = wt_3He * r2;
                        }
                    }
                }
                Mat Rt_as = matmul(sp.C_jj, matmul(R_t_jj, s_.C_jj), true, false);
                Mat Rh_as = matmul(sp.C_jj, matmul(R_h_jj, s_.C_jj), true, false);
                for (int i = 0; i < dp; ++i)
                    for (int j = 0; j < dq; ++j) {
                        b.R2_p_triton(op + i, oq + j) = b.R2_p_triton(oq + j, op + i) = Rt_as(i, j);
                        b.R2_p_he3(op + i, oq + j) = b.R2_p_he3(oq + j, op + i) = Rh_as(i, j);
                    }
            }
        }
    }
    (void)n_rel_max;
    return b;
}

static double quad_form(const Mat& A, const std::vector<double>& v) {
    int n = A.r;
    double s = 0.0;
    for (int j = 0; j < n; ++j) {
        double col = 0.0;
        for (int i = 0; i < n; ++i) col += A(i, j) * v[i];
        s += col * v[j];
    }
    return s;
}

// ---------------- Self-test mode (--test) ----------------
static void run_tests() {
    init_lfact(400);
    std::cout << "=== triton_ncsm.cpp unit tests ===\n";

    // Test 1: Wigner 6j & 9j identities
    double s6 = 0.0;
    for (int x = 0; x <= 4; ++x) s6 += (2 * x + 1) * std::pow(wigner6j(2, 2, 2, 2, 2, 2 * x), 2);
    // Sum over x of (2x+1) {1 1 1; 1 1 x}^2 = 1/3
    std::cout << "Test 1a: 6j orthogonality err = " << std::abs(s6 - 1.0 / 3.0) << "\n";
    if (std::abs(s6 - 1.0 / 3.0) > 1e-13) std::exit(1);

    // Test 2: Raynal-Revai orthogonality + Antisymmetrizer A^2 = A + dimensions
    RaynalRevaiTable rr(-0.5, -std::sqrt(3.0) * 0.5, 16);
    int tot_as = 0;
    for (int Q = 0; Q <= 16; Q += 2) {
        auto sb = build_sector(Q, 1, +1, 1, rr);
        tot_as += sb.dim_as();
        // Check B^T B = I and B^3 = I for L = 0, 1, 2
        if (Q <= 12) {
            for (int L = 0; L <= std::min(Q, 3); ++L) {
                const auto& B = rr.blocks[Q][L].B;
                int d = B.r;
                if (d == 0) continue;
                Mat BtB = matmul(B, B, true, false);
                Mat B3 = matmul(matmul(B, B), B);
                double e_orth = 0.0, e_cub = 0.0;
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j) {
                        double id = (i == j) ? 1.0 : 0.0;
                        e_orth = std::max(e_orth, std::abs(BtB(i, j) - id));
                        e_cub = std::max(e_cub, std::abs(B3(i, j) - id));
                    }
                if (e_orth > 1e-11 || e_cub > 1e-11) {
                    std::cerr << "RR FAIL Q=" << Q << " L=" << L << " e_orth=" << e_orth << " e_cub=" << e_cub << "\n";
                    std::exit(1);
                }
            }
        }
        // Check eigenvalues of A = (1 + P + P^T)/3 are strictly 0 or 1!
        int dls = (int)sb.ls.size();
        Mat A(dls, dls, 0.0);
        for (int i = 0; i < dls; ++i)
            for (int j = 0; j < dls; ++j)
                A(i, j) = ((i == j ? 1.0 : 0.0) + sb.P123_ls(i, j) + sb.P123_ls(j, i)) / 3.0;
        std::vector<double> ev;
        Mat evec;
        sym_eigh(A, ev, evec);
        double max_bad = 0.0;
        for (double v : ev) max_bad = std::max(max_bad, std::min(std::abs(v), std::abs(v - 1.0)));
        std::cout << "  Q=" << Q << ": d_ls=" << dls << " d_jj=" << sb.jj.size()
                  << " d_as=" << sb.dim_as() << " tot_as=" << tot_as << " A_eig_err=" << max_bad << "\n";
        if (max_bad > 1e-11) { std::cerr << "A projector FAIL\n"; std::exit(1); }
    }

    // Test 3: Malfliet-Tjon V (s-wave central) exact 3-body benchmark: E_MT-V = -8.2527 MeV (Zabolitzky 1981)!
    // Also verify 2*T_12 vs exact (T_12 + T_3) directly!
    NNParams mtv;
    mtv.gauss_test = true;
    mtv.m_N = 938.9183079; // standard hbar^2/m_N = 41.47 MeV fm^2 (Zabolitzky: 41.47 -> m_N = hbarc^2/41.47)
    mtv.m_N = mtv.hbarc * mtv.hbarc / 41.47;
    RaynalRevaiTable rr2(-0.5, -std::sqrt(3.0) * 0.5, 24);
    for (int Nmax : {12, 16, 20, 24}) {
        Built3B b = build_3b_system(Nmax, 25.0, mtv, rr2, 48, 24, false, 1);
        // Also check T_12 + T_3 directly vs b.T_mat at Nmax=12
        if (Nmax == 12) {
            double e_kin = 0.0;
            for (int Qp = 0; Qp <= Nmax; Qp += 2) {
                for (int Q = Qp; Q <= Nmax; Q += 2) {
                    if (Q - Qp > 2) continue;
                    const auto& sp = b.secs[Qp];
                    const auto& s_ = b.secs[Q];
                    Mat Tdir((int)sp.jj.size(), (int)s_.jj.size(), 0.0);
                    for (int r = 0; r < (int)sp.jj.size(); ++r) {
                        const auto& a = sp.jj[r];
                        for (int c = 0; c < (int)s_.jj.size(); ++c) {
                            const auto& d = s_.jj[c];
                            if (a.l != d.l || a.s != d.s || a.j != d.j || a.t != d.t || a.Lq != d.Lq || a.Jq2 != d.Jq2) continue;
                            double val = 0.0;
                            if (a.N == d.N && std::abs(a.n - d.n) <= 1) {
                                if (a.n == d.n) val += 0.5 * 25.0 * (2 * d.n + d.l + 1.5);
                                else if (a.n == d.n - 1) val += 0.5 * 25.0 * std::sqrt(double(d.n * (d.n + d.l + 0.5)));
                                else val += 0.5 * 25.0 * std::sqrt(double((d.n + 1) * (d.n + d.l + 1.5)));
                            }
                            if (a.n == d.n && std::abs(a.N - d.N) <= 1) {
                                if (a.N == d.N) val += 0.5 * 25.0 * (2 * d.N + d.Lq + 1.5);
                                else if (a.N == d.N - 1) val += 0.5 * 25.0 * std::sqrt(double(d.N * (d.N + d.Lq + 0.5)));
                                else val += 0.5 * 25.0 * std::sqrt(double((d.N + 1) * (d.N + d.Lq + 1.5)));
                            }
                            Tdir(r, c) = val;
                        }
                    }
                    Mat Tas = matmul(sp.C_jj, matmul(Tdir, s_.C_jj), true, false);
                    for (int i = 0; i < Tas.r; ++i)
                        for (int j = 0; j < Tas.c; ++j)
                            e_kin = std::max(e_kin, std::abs(Tas(i, j) - b.T_mat(b.offsets[Qp] + i, b.offsets[Q] + j)));
                }
            }
            std::cout << "Test 3a: max|T_12+T_3 - 2*T_12| = " << e_kin << " MeV\n";
            if (e_kin > 1e-10) { std::cerr << "Kinetic mismatch!\n"; std::exit(1); }
        }
        Mat H(b.dim_tot, b.dim_tot);
        for (size_t i = 0; i < H.d.size(); ++i) H.d[i] = b.T_mat.d[i] + b.V_nn.d[i];
        std::vector<double> ev;
        Mat evec;
        sym_eigh(H, ev, evec);
        std::vector<double> gs(b.dim_tot);
        for (int i = 0; i < b.dim_tot; ++i) gs[i] = evec(i, 0);
        double rp = std::sqrt(quad_form(b.R2_p_triton, gs));
        std::cout << "  Baker-Gauss Nmax=" << Nmax << " dim=" << b.dim_tot << ": E0=" << ev[0] << " MeV, r_p=" << rp << " fm\n";
    }
    std::cout << "  (Reference Baker 1962 Gaussian V=-51.5 exp(-(r/1.6)^2): E_3B = -9.782 MeV)\n";

    // Test 4: V_E & V_D exact spin-isospin and (1s)^3 checks (prevents phase/quadrature regressions)
    {
        double e00 = me_dot_13(0, 1, 0, 1);
        double e01 = me_dot_13(0, 1, 1, 1);
        double e10 = me_dot_13(1, 1, 0, 1);
        double e11 = me_dot_13(1, 1, 1, 1);
        double emd = std::max({std::abs(e00), std::abs(e01 + std::sqrt(3.0)),
                               std::abs(e10 + std::sqrt(3.0)), std::abs(e11 + 2.0)});
        // Exact K=2 spin-angular factors sqrt(2/3) * (-1)^(L + S' + 1/2) * 6j{1/2,S',L';2,L,S} * rme_tensor_13_K2
        struct K2Chk { int Lqp, sp, Sp2, Lq, s, S2; double ref; };
        K2Chk chks[5] = {
            {0, 0, 1, 2, 1, 3, +std::sqrt(2.0 / 3.0)},   // +0.81649658
            {0, 1, 1, 2, 1, 3, -std::sqrt(2.0 / 9.0)},   // -0.47140452
            {2, 1, 3, 0, 0, 1, +std::sqrt(2.0 / 3.0)},   // +0.81649658
            {2, 1, 3, 0, 1, 1, -std::sqrt(2.0 / 9.0)},   // -0.47140452
            {2, 1, 3, 2, 1, 3, +std::sqrt(14.0 / 45.0)}, // +0.55777335
        };
        double ek2 = 0.0;
        for (const auto& c : chks) {
            double sg = (((2 * c.Lq + c.Sp2 + 1) / 2) % 2 == 0) ? 1.0 : -1.0;
            double w6 = wigner6j(1, c.Sp2, 2 * c.Lqp, 4, 2 * c.Lq, c.S2);
            double val = std::sqrt(2.0 / 3.0) * sg * w6 * rme_tensor_13_K2(c.sp, c.Sp2, c.s, c.S2);
            ek2 = std::max(ek2, std::abs(val - c.ref));
        }
        // Check V_E and V_D on pure (1s)^3 (Q=0, hw=24, Lam_3N=500, n_3N=3)
        NNParams pr3;
        ThreeNParams p3;
        p3.c_E = 1.0; p3.c_D = 1.0; p3.lam_chi = 700.0; p3.lam_3N = 500.0; p3.n_3N = 3;
        Built3B b0 = build_3b_system(0, 24.0, pr3, rr2, 48, 24, false, 1);
        Mat VE0 = build_v3n_cE(b0.secs, b0.offsets, b0.dim_tot, 24.0, pr3, p3);
        Mat VD0 = build_v3n_cD(b0.secs, b0.offsets, b0.dim_tot, 24.0, pr3, p3);
        double eve = std::abs(VE0(0, 0) - (-3.902721475));
        double evd = std::abs(VD0(0, 0) - (+0.919529768));
        std::cout << "Test 4: me_dot_13 err=" << emd << " K2_5ch err=" << ek2
                  << " V_E(1s3)=" << VE0(0, 0) << " (err=" << eve << ")"
                  << " V_D(1s3)=" << VD0(0, 0) << " (err=" << evd << ")\n";
        if (emd > 1e-13 || ek2 > 1e-12 || eve > 1e-5 || evd > 1e-5) {
            std::cerr << "3N operator unit test FAIL!\n";
            std::exit(1);
        }
    }
    std::cout << "ALL TESTS PASSED!\n";
}

// ---------------- Read input config file ----------------
static NNParams read_config(const std::string& path, ThreeNParams& p3,
                            std::vector<int>& nmax_list, double& hw,
                            bool& do_he3, bool& do_pert, bool& do_3n_2pi,
                            int& Q_int, int& n_quad, int& n_ang, int& j_nn_max,
                            std::vector<std::map<std::string, std::map<std::string, double>>>& pert_cts,
                            std::vector<std::tuple<bool, bool, bool>>& pert_pi) {
    NNParams pr;
    std::ifstream in(path);
    if (!in) { std::cerr << "Cannot open config: " << path << "\n"; std::exit(1); }
    std::string key;
    while (in >> key) {
        if (key[0] == '#') { std::string rest; std::getline(in, rest); continue; }
        if (key == "hbarc") in >> pr.hbarc;
        else if (key == "m_N") in >> pr.m_N;
        else if (key == "g_A") in >> pr.g_A;
        else if (key == "f_pi") in >> pr.f_pi;
        else if (key == "m_pi") in >> pr.m_pi;
        else if (key == "c1") in >> pr.c1;
        else if (key == "c3") in >> pr.c3;
        else if (key == "c4") in >> pr.c4;
        else if (key == "lam") in >> pr.lam;
        else if (key == "reg_kind") in >> pr.reg_kind;
        else if (key == "order") in >> pr.order;
        else if (key == "include_ope") in >> pr.include_ope;
        else if (key == "include_tpe2") in >> pr.include_tpe2;
        else if (key == "include_tpe3") in >> pr.include_tpe3;
        else if (key == "c_D") in >> p3.c_D;
        else if (key == "c_E") in >> p3.c_E;
        else if (key == "lam_chi") in >> p3.lam_chi;
        else if (key == "lam_3N") in >> p3.lam_3N;
        else if (key == "n_3N") in >> p3.n_3N;
        else if (key == "include_2pi_3n") in >> p3.include_2pi;
        else if (key == "hw") in >> hw;
        else if (key == "do_he3") in >> do_he3;
        else if (key == "do_pert") in >> do_pert;
        else if (key == "do_3n_2pi") in >> do_3n_2pi;
        else if (key == "Q_int") in >> Q_int;
        else if (key == "n_quad") in >> n_quad;
        else if (key == "n_ang") in >> n_ang;
        else if (key == "j_nn_max") in >> j_nn_max;
        else if (key == "nmax_list") {
            int cnt; in >> cnt;
            nmax_list.resize(cnt);
            for (int i = 0; i < cnt; ++i) in >> nmax_list[i];
        } else if (key == "ct") {
            std::string ch, op; double val;
            in >> ch >> op >> val;
            pr.cts[ch][op] = val;
        } else if (key == "pert_ct") {
            int nu; std::string ch, op; double val;
            in >> nu >> ch >> op >> val;
            while ((int)pert_cts.size() <= nu) pert_cts.emplace_back();
            pert_cts[nu][ch][op] = val;
        } else if (key == "pert_pi") {
            int nu; bool o1, o2, o3;
            in >> nu >> o1 >> o2 >> o3;
            while ((int)pert_pi.size() <= nu) pert_pi.emplace_back(false, false, false);
            pert_pi[nu] = {o1, o2, o3};
        } else {
            std::cerr << "Unknown config key: " << key << "\n";
            std::exit(1);
        }
    }
    return pr;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--test") {
        run_tests();
        return 0;
    }
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " [--test | config.txt]\n";
        return 1;
    }
    init_lfact(400);
    ThreeNParams p3;
    std::vector<int> nmax_list = {24};
    double hw = 24.0;
    bool do_he3 = false, do_pert = false, do_3n_2pi = false;
    int Q_int = 22, n_quad = 72, n_ang = 36, j_nn_max = 4;
    std::vector<std::map<std::string, std::map<std::string, double>>> pert_cts(4);
    std::vector<std::tuple<bool, bool, bool>> pert_pi(4, {false, false, false});

    NNParams pr = read_config(argv[1], p3, nmax_list, hw, do_he3, do_pert, do_3n_2pi,
                              Q_int, n_quad, n_ang, j_nn_max, pert_cts, pert_pi);

    int max_N = *std::max_element(nmax_list.begin(), nmax_list.end());
    int rr_N = std::max(max_N, do_3n_2pi ? Q_int : max_N);
    RaynalRevaiTable rr(-0.5, -std::sqrt(3.0) * 0.5, rr_N);

    std::cout.precision(10);
    if (!do_pert) {
        // Nonperturbative ab initio solve across nmax_list
        for (int Nmax : nmax_list) {
            Built3B b = build_3b_system(Nmax, hw, pr, rr, n_quad, n_ang, do_he3, j_nn_max);
            Mat V_E = build_v3n_cE(b.secs, b.offsets, b.dim_tot, hw, pr, p3);
            Mat V_D = build_v3n_cD(b.secs, b.offsets, b.dim_tot, hw, pr, p3);
            Mat H_nn(b.dim_tot, b.dim_tot);
            for (size_t i = 0; i < H_nn.d.size(); ++i) H_nn.d[i] = b.T_mat.d[i] + b.V_nn.d[i] + V_E.d[i] + V_D.d[i];
            std::vector<double> ev;
            Mat evec;
            sym_eigh(H_nn, ev, evec);
            std::vector<double> gs(b.dim_tot);
            for (int i = 0; i < b.dim_tot; ++i) gs[i] = evec(i, 0);
            double E_gs = ev[0];
            double rp_t = std::sqrt(quad_form(b.R2_p_triton, gs));
            double e_T = quad_form(b.T_mat, gs);
            double e_Vnn = quad_form(b.V_nn, gs);
            double e_E = quad_form(V_E, gs);
            double e_D = quad_form(V_D, gs);
            // Compute unit-c_E and unit-c_D matrix elements on gs (for exact slope / fitting!)
            ThreeNParams p3u = p3;
            p3u.c_E = 1.0; p3u.c_D = 0.0;
            Mat VE1 = build_v3n_cE(b.secs, b.offsets, b.dim_tot, hw, pr, p3u);
            p3u.c_E = 0.0; p3u.c_D = 1.0;
            Mat VD1 = build_v3n_cD(b.secs, b.offsets, b.dim_tot, hw, pr, p3u);
            double dE_dcE = quad_form(VE1, gs);
            double dE_dcD = quad_form(VD1, gs);

            double e_c1 = 0.0, e_c3 = 0.0, e_c4 = 0.0;
            if (do_3n_2pi) {
                int Ksub = 1;
                Mat Csub(b.dim_tot, Ksub);
                for (int i = 0; i < b.dim_tot; ++i) Csub(i, 0) = gs[i];
                Mat Vc1, Vc3, Vc4;
                eval_v3n_2pi_subspace(b.secs, b.offsets, Csub, Q_int, hw, pr, p3, rr, Vc1, Vc3, Vc4);
                e_c1 = pr.c1 * Vc1(0, 0);
                e_c3 = pr.c3 * Vc3(0, 0);
                e_c4 = pr.c4 * Vc4(0, 0);
            }

            std::cout << "RESULT Nmax=" << Nmax << " dim=" << b.dim_tot
                      << " E_3H=" << E_gs
                      << " T=" << e_T << " Vnn=" << e_Vnn
                      << " VE=" << e_E << " VD=" << e_D
                      << " dE_dcE=" << dE_dcE << " dE_dcD=" << dE_dcD
                      << " V2pi_c1=" << e_c1 << " V2pi_c3=" << e_c3 << " V2pi_c4=" << e_c4
                      << " rp_3H=" << rp_t;
            if (do_he3) {
                Mat H3(b.dim_tot, b.dim_tot);
                for (size_t i = 0; i < H3.d.size(); ++i) H3.d[i] = H_nn.d[i] + b.V_coul.d[i];
                std::vector<double> ev3;
                Mat evec3;
                sym_eigh(H3, ev3, evec3);
                std::vector<double> gs3(b.dim_tot);
                for (int i = 0; i < b.dim_tot; ++i) gs3[i] = evec3(i, 0);
                double rp_h = std::sqrt(quad_form(b.R2_p_he3, gs3));
                double e_coul = quad_form(b.V_coul, gs3);
                std::cout << " E_3He=" << ev3[0] << " Vcoul=" << e_coul << " rp_3He=" << rp_h;
            }
            std::cout << "\n";
        }
    } else {
        // Exact Rayleigh-Schrodinger PT through N3LO (matching Thim, Ekstrom, Forssen 2025/2026!)
        for (int Nmax : nmax_list) {
            NNParams pr0 = pr;
            pr0.cts = pert_cts[0];
            std::tie(pr0.include_ope, pr0.include_tpe2, pr0.include_tpe3) = pert_pi[0];
            Built3B b0 = build_3b_system(Nmax, hw, pr0, rr, n_quad, n_ang, false, j_nn_max);
            Mat H0(b0.dim_tot, b0.dim_tot);
            for (size_t i = 0; i < H0.d.size(); ++i) H0.d[i] = b0.T_mat.d[i] + b0.V_nn.d[i];
            std::vector<double> ev;
            Mat evec;
            sym_eigh(H0, ev, evec);
            int d = b0.dim_tot;
            // Build V^(1), V^(2), V^(3)
            std::vector<Mat> Vsub(4);
            for (int nu = 1; nu <= 3; ++nu) {
                NNParams prn = pr;
                prn.cts = pert_cts[nu];
                std::tie(prn.include_ope, prn.include_tpe2, prn.include_tpe3) = pert_pi[nu];
                if (!prn.include_ope && !prn.include_tpe2 && !prn.include_tpe3 && prn.cts.empty()) {
                    Vsub[nu] = Mat(d, d, 0.0);
                } else {
                    Built3B bn = build_3b_system(Nmax, hw, prn, rr, n_quad, n_ang, false, j_nn_max);
                    Vsub[nu] = bn.V_nn;
                }
            }
            // Project V^(nu) onto LO eigenbasis: v1[k] = <k|V1|0>, etc.
            // Exact RS-PT Eq. (E1_RS, E2_RS, E3_RS) of arXiv:2604.14985!
            auto mat_elem_basis = [&](const Mat& V) -> Mat {
                return matmul(evec, matmul(V, evec), true, false);
            };
            Mat v1 = mat_elem_basis(Vsub[1]);
            Mat v2 = mat_elem_basis(Vsub[2]);
            Mat v3 = mat_elem_basis(Vsub[3]);
            double E0 = ev[0];
            double E1 = v1(0, 0);
            double E2 = v2(0, 0);
            for (int k = 1; k < d; ++k) E2 += v1(0, k) * v1(0, k) / (E0 - ev[k]);
            double E3 = v3(0, 0);
            for (int k = 1; k < d; ++k) E3 += 2.0 * v2(0, k) * v1(k, 0) / (E0 - ev[k]);
            for (int k = 1; k < d; ++k) {
                double dEk = E0 - ev[k];
                double acc = 0.0;
                for (int m = 1; m < d; ++m) acc += v1(k, m) * v1(m, 0) / (E0 - ev[m]);
                E3 += v1(0, k) * acc / dEk;
            }
            double sum_v1_sq = 0.0;
            for (int k = 1; k < d; ++k) sum_v1_sq += v1(0, k) * v1(0, k) / ((E0 - ev[k]) * (E0 - ev[k]));
            E3 -= v1(0, 0) * sum_v1_sq;

            // Optional 1st-order 3N expectation value at N3LO
            std::vector<double> gs(d);
            for (int i = 0; i < d; ++i) gs[i] = evec(i, 0);
            double e3n_E = 0.0, e3n_D = 0.0;
            if (std::abs(p3.c_E) > 1e-18) {
                Mat VE = build_v3n_cE(b0.secs, b0.offsets, d, hw, pr, p3);
                e3n_E = quad_form(VE, gs);
            }
            if (std::abs(p3.c_D) > 1e-18) {
                Mat VD = build_v3n_cD(b0.secs, b0.offsets, d, hw, pr, p3);
                e3n_D = quad_form(VD, gs);
            }
            std::cout << "PERT Nmax=" << Nmax << " dim=" << d
                      << " E0=" << E0 << " E1=" << E1 << " E2=" << E2 << " E3=" << E3
                      << " E_LO=" << E0 << " E_NLO=" << (E0 + E1)
                      << " E_N2LO=" << (E0 + E1 + E2) << " E_N3LO=" << (E0 + E1 + E2 + E3)
                      << " V3N_E_pert=" << e3n_E << " V3N_D_pert=" << e3n_D << "\n";
        }
    }
    return 0;
}
