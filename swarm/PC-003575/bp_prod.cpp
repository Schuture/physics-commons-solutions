#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <random>

// Fast 1RSB m=1 (planted reconstruction) BP population dynamics for Model R (random-shift CCP).
// Clock discretization p = q * d, forbidden |a - b|_p < d (2d - 1 states). Mean degree c = 2 * alpha.
// Also computes exact discrete clock Kesten-Stigum threshold c_KS(q, d) and continuum c_KS(q, inf).

struct PopBP {
    int q, d, p, n_allow, U;
    std::vector<double> nu, tmp_out, tmp_hat, pref, ctab, stab;
    std::mt19937_64 rng;

    PopBP(int q_, int d_, int U_, uint64_t seed)
        : q(q_), d(d_), p(q_ * d_), n_allow(q_ * d_ - (2 * d_ - 1)), U(U_),
          nu((size_t)U_ * (q_ * d_), 0.0),
          tmp_out(q_ * d_), tmp_hat(q_ * d_), pref(2 * q_ * d_ + 1),
          ctab(q_ * d_), stab(q_ * d_), rng(seed) {
        for (int i = 0; i < U; ++i) nu[(size_t)i * p + 0] = 1.0;
        for (int a = 0; a < p; ++a) {
            double ang = 2.0 * M_PI * a / p;
            ctab[a] = std::cos(ang); stab[a] = std::sin(ang);
        }
    }

    // Fast O(p) circular convolution without modulo in inner loop.
    // hat[a] = 1 - sum_{|x-a|<d} m[(x - shift) mod p]
    inline void compute_hat(const double* m, int shift, double* hat) {
        pref[0] = 0.0;
        double s = 0.0;
        for (int i = 0; i < p; ++i) { s += m[i]; pref[i + 1] = s; }
        for (int i = 0; i < p; ++i) { s += m[i]; pref[p + i + 1] = s; }
        // For index a in [0, p), unshifted center is u = (a - shift) mod p in [0, p).
        // Forbidden window is [u - w, u + w] mod p, i.e., [(u + p - w), (u + p + w)] in pref (if u >= w),
        // or simply map center to [w, p + w - 1]: add p whenever idx < w!
        int w = d - 1;
        int w2 = 2 * w + 1;
        // Start with u0 = (0 - shift + p) % p. If u0 < p - w, [u0 - w + p, u0 + w + p] fits in [0, 2p].
        int lo = p - shift - w;
        if (lo < 0) lo += p;
        for (int a = 0; a < p; ++a) {
            double forb = pref[lo + w2] - pref[lo];
            double val = 1.0 - forb;
            hat[a] = (val > 0.0) ? val : 0.0;
            if (++lo >= p) lo -= p;
        }
    }

    double step(double c) {
        std::poisson_distribution<int> pois(c);
        std::uniform_int_distribution<int> uU(0, U - 1);
        std::uniform_int_distribution<int> uB(d, p - d);
        std::vector<double> new_nu((size_t)U * p, 0.0);
        for (int i = 0; i < U; ++i) {
            int deg = pois(rng);
            for (int a = 0; a < p; ++a) tmp_out[a] = 1.0;
            for (int k = 0; k < deg; ++k) {
                compute_hat(&nu[(size_t)uU(rng) * p], uB(rng), tmp_hat.data());
                double mx = 0.0;
                for (int a = 0; a < p; ++a) {
                    tmp_out[a] *= tmp_hat[a];
                    if (tmp_out[a] > mx) mx = tmp_out[a];
                }
                if (mx <= 0.0) { tmp_out[0] = 1.0; mx = 1.0; }
                double inv = 1.0 / mx;
                for (int a = 0; a < p; ++a) tmp_out[a] *= inv;
            }
            double sum = 0.0;
            for (int a = 0; a < p; ++a) sum += tmp_out[a];
            if (sum <= 0.0) { tmp_out[0] = 1.0; sum = 1.0; }
            double inv = 1.0 / sum;
            double* dst = &new_nu[(size_t)i * p];
            for (int a = 0; a < p; ++a) dst[a] = tmp_out[a] * inv;
        }
        nu.swap(new_nu);
        double qsum = 0.0;
        for (int i = 0; i < U; ++i) {
            const double* m = &nu[(size_t)i * p];
            double cr = 0.0, ci = 0.0;
            for (int a = 0; a < p; ++a) { cr += m[a] * ctab[a]; ci += m[a] * stab[a]; }
            qsum += cr * cr + ci * ci;
        }
        return qsum / U;
    }

    // Rao-Blackwellized complexity: compute E_{deg ~ Pois(c)} directly using fixed sample of nodes
    void complexity(double c, int n_node, int n_edge, double& sig, double& se) {
        std::poisson_distribution<int> pois(c);
        std::uniform_int_distribution<int> uU(0, U - 1);
        std::uniform_int_distribution<int> uB(d, p - d);
        double ns = 0, ns2 = 0;
        for (int i = 0; i < n_node; ++i) {
            int deg = pois(rng);
            for (int a = 0; a < p; ++a) tmp_out[a] = 1.0;
            double lZ = 0.0;
            for (int k = 0; k < deg; ++k) {
                compute_hat(&nu[(size_t)uU(rng) * p], uB(rng), tmp_hat.data());
                double mx = 0.0;
                for (int a = 0; a < p; ++a) { tmp_out[a] *= tmp_hat[a]; if (tmp_out[a] > mx) mx = tmp_out[a]; }
                if (mx <= 0.0) mx = 1e-300;
                double inv = 1.0 / mx;
                for (int a = 0; a < p; ++a) tmp_out[a] *= inv;
                lZ += std::log(mx);
            }
            double sum = 0.0;
            for (int a = 0; a < p; ++a) sum += tmp_out[a];
            lZ += std::log(std::max(sum, 1e-300));
            ns += lZ; ns2 += lZ * lZ;
        }
        double mn = ns / n_node;
        double vn = (ns2 / n_node - mn * mn) / n_node;

        double es = 0, es2 = 0;
        for (int i = 0; i < n_edge; ++i) {
            compute_hat(&nu[(size_t)uU(rng) * p], uB(rng), tmp_hat.data());
            const double* m1 = &nu[(size_t)uU(rng) * p];
            double z = 0.0;
            for (int a = 0; a < p; ++a) z += m1[a] * tmp_hat[a];
            double lz = std::log(std::max(z, 1e-300));
            es += lz; es2 += lz * lz;
        }
        double me = es / n_edge;
        double ve = (es2 / n_edge - me * me) / n_edge;
        double s_para = std::log((double)p) + 0.5 * c * std::log((double)n_allow / (double)p);
        sig = s_para - (mn - 0.5 * c * me);
        se = std::sqrt(vn + 0.25 * c * c * ve);
    }
};

static double c_ks_disc(int q, int d) {
    int p = q * d;
    int n_allow = p - (2 * d - 1);
    double lam = std::sin(M_PI * (2 * d - 1) / p) / (n_allow * std::sin(M_PI / p));
    return 1.0 / (lam * lam);
}

int main(int argc, char** argv) {
    int q = atoi(argv[1]), d = atoi(argv[2]), U = atoi(argv[3]), niter = atoi(argv[4]);
    double c = atof(argv[5]);
    double th = 2.0 * M_PI / q;
    double cks_inf = std::pow((M_PI - th) / std::sin(th), 2);
    double cks_d = c_ks_disc(q, d);
    PopBP bp(q, d, U, 20261225ULL + q * 31 + d * 7 + (int)(c * 100));
    double qov = 1.0;
    for (int t = 1; t <= niter; ++t) {
        qov = bp.step(c);
        if (qov < 1e-4 && t >= 20) break;
    }
    double sig = 0, se = 0;
    bp.complexity(c, 4 * U, 4 * U, sig, se);
    printf("BP q=%2d d=%2d p=%3d c=%6.2f alpha=%5.2f cKS_d=%6.2f cKS_inf=%6.2f qov=%.5f Sigma=%+.4f+/-%.4f\n",
           q, d, q * d, c, 0.5 * c, cks_d, cks_inf, qov, sig, se);
    fflush(stdout);
    return 0;
}
