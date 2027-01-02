// Positive determinant series, and one-site occupation marker derivatives.
#include <vector>
#include <cmath>
#include <complex>

using ld = long double;
using cd = std::complex<double>;

// For s the singular values of the symmetric submatrix. Each row of result
// holds physical containment probabilities at N=0,...,limit, then the sum
// to infinity. Never sum an alternating expression here.
extern "C" void containment(int count, int h, int k, double mean, int limit,
                            const double* sv, ld* result) {
    ld u = ld(mean)/(1+ld(mean)), init = 1;
    for (int i = 0; i < k/2; ++i) init /= (1+ld(mean));
    if (k%2) init /= std::sqrt(1+ld(mean));
    std::vector<ld> p(limit+1);
    for (int b = 0; b < count; ++b, result += limit+2) {
        std::fill(p.begin(), p.end(), 0);
        ld sum = init;
        for (int i = 0; i < h; ++i) {
            ld s = *sv++, x = u*s*s, power = x;
            sum /= std::sqrt(1-x);
            for (int j = 1; j <= limit; ++j, power *= x) p[j] += power;
        }
        result[0] = init;
        result[limit+1] = sum;
        for (int l = 1; l <= limit; ++l) {
            ld coeff = 0;
            for (int j = 1; j <= l; ++j) coeff += result[l-j]*p[j];
            result[l] = coeff/(2*l);
        }
    }
}

// g = coefficients at unit squeezing. F2,F3 give occupation factorial
// moments before dividing by g, including the factor 1/2!,1/3!, summed
// over the h sites. Compute by the one-site Wick generating functions.
// left and right are row-major spectral weights of normal and anomalous
// covariances. Leave the arrays unused for degree zero.
extern "C" void scores(int count, int h, int limit, int degree,
                        const double* squared, const double* left,
                        const cd* right, double* out) {
    const int L = limit+1;
    std::vector<double> p(L), v(L*h), x(L), x2(L), f2(L), f3(L);
    std::vector<cd> y(L);
    for (int b = 0; b < count; ++b) {
        double *g = out, *a2 = out+L, *a3 = out+2*L;
        out += 3*L;
        std::fill(p.begin(), p.end(), 0);
        for (int i = 0; i < h; ++i) {
            double u = squared[b*h+i], power = 1;
            for (int j = 0; j <= limit; ++j, power *= u) {
                v[h*j+i] = power;
                p[j] += power;
            }
        }
        g[0] = 1;
        for (int j = 1; j <= limit; ++j) {
            double term = 0;
            for (int t = 1; t <= j; ++t) term += g[j-t]*p[t];
            g[j] = term/(2*j);
        }
        if (degree == 0) continue;
        std::fill(f2.begin(), f2.end(), 0);
        std::fill(f3.begin(), f3.end(), 0);
        for (int i = 0; i < h; ++i, left += h, right += h) {
            for (int j = 0; j <= limit; ++j) {
                double normal = 0;
                cd anomalous = 0;
                for (int t = 0; t < h; ++t) {
                    normal += left[t]*v[h*j+t];
                    anomalous += right[t]*v[h*j+t];
                }
                x[j] = j ? normal : 0;
                y[j] = anomalous;
            }
            for (int j = 1; j <= limit; ++j) {
                double xx = 0, yy = 0;
                for (int t = 0; t < j; ++t) {
                    xx += x[t]*x[j-t];
                    yy += std::real(y[t]*std::conj(y[j-1-t]));
                }
                x2[j] = xx+1.5*yy;
                f2[j] += xx+0.5*yy;
            }
            if (degree == 3) {
                for (int j = 2; j <= limit; ++j)
                    for (int t = 1; t < j; ++t) f3[j] += x[t]*x2[j-t];
            }
        }
        for (int j = 1; j <= limit; ++j) {
            double s2 = 0, s3 = 0;
            for (int t = 1; t <= j; ++t) {
                s2 += g[j-t]*f2[t];
                s3 += g[j-t]*f3[t];
            }
            a2[j] = s2;
            a3[j] = s3;
        }
    }
}

