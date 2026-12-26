// fullbox_bg_check.cpp — Exact 3D Periodic Reciprocal-Lattice Full-Box S_total(q) & Liquid Background Subtraction Check
// Directly tests Harland-van Megen / Schoepe background subtraction S_sub(q) = S_total(q) - (1-X)*S_liq(q)
// on the FULL simulation box (crystal + surrounding metastable fluid), verifying whether liquid-crystal cross
// correlations bias the (111) Bragg peak FWHM w_111 compared to the isolated-cluster Debye S_crys(q).
//
// Compile: g++ -O3 -march=native -std=c++17 -o fullbox_bg_check fullbox_bg_check.cpp -lm
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Snapshot {
    int N = 0;
    double L = 1.0, sim_time = 0.0;
    std::vector<double> rx, ry, rz, diam;
};

static Snapshot read_snap(const std::string& path) {
    Snapshot s;
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) { std::perror(path.c_str()); std::exit(1); }
    int32_t n32 = 0;
    if (std::fread(&n32, sizeof(int32_t), 1, fp) != 1) std::exit(1);
    if (std::fread(&s.L, sizeof(double), 1, fp) != 1) std::exit(1);
    if (std::fread(&s.sim_time, sizeof(double), 1, fp) != 1) std::exit(1);
    s.N = n32;
    std::vector<double> buf(4 * s.N);
    if (std::fread(buf.data(), sizeof(double), 4 * s.N, fp) != (size_t)(4 * s.N)) std::exit(1);
    std::fclose(fp);
    s.rx.resize(s.N); s.ry.resize(s.N); s.rz.resize(s.N); s.diam.resize(s.N);
    for (int i = 0; i < s.N; ++i) {
        s.rx[i] = buf[4*i+0]; s.ry[i] = buf[4*i+1]; s.rz[i] = buf[4*i+2]; s.diam[i] = buf[4*i+3];
    }
    return s;
}

// Compute exact shell-averaged S(q) for all periodic wavevectors q = (2*pi/L)*(nx,ny,nz) with q in [qmin, qmax]
static void compute_box_Sq(const Snapshot& s, double qmin, double qmax, double dq,
                           std::vector<double>& q_centers, std::vector<double>& Sq_mean)
{
    double dk = 2.0 * PI / s.L;
    int nmax = (int)std::ceil(qmax / dk);
    int nbins = (int)std::ceil((qmax - qmin) / dq);
    q_centers.resize(nbins);
    std::vector<double> sumS(nbins, 0.0);
    std::vector<int> cnt(nbins, 0);
    for (int b = 0; b < nbins; ++b) q_centers[b] = qmin + (b + 0.5) * dq;

    // Precompute exp(i * dk * n * x_j) via recurrence for n = -nmax..nmax -> O(N * nmax) per axis!
    int N = s.N;
    int span = 2 * nmax + 1;
    std::vector<double> cx(span * N), sx(span * N);
    std::vector<double> cy(span * N), sy(span * N);
    std::vector<double> cz((nmax + 1) * N), sz((nmax + 1) * N);

    for (int i = 0; i < N; ++i) {
        double ax = dk * s.rx[i], ay = dk * s.ry[i], az = dk * s.rz[i];
        double c1x = std::cos(ax), s1x = std::sin(ax);
        double c1y = std::cos(ay), s1y = std::sin(ay);
        double c1z = std::cos(az), s1z = std::sin(az);
        // n = 0
        cx[nmax * N + i] = 1.0; sx[nmax * N + i] = 0.0;
        cy[nmax * N + i] = 1.0; sy[nmax * N + i] = 0.0;
        cz[0 * N + i] = 1.0;    sz[0 * N + i] = 0.0;
        double crx = 1.0, six = 0.0, cry = 1.0, siy = 0.0, crz = 1.0, siz = 0.0;
        for (int n = 1; n <= nmax; ++n) {
            double ncrx = crx * c1x - six * s1x;
            double nsix = crx * s1x + six * c1x;
            crx = ncrx; six = nsix;
            cx[(nmax + n) * N + i] = crx;  sx[(nmax + n) * N + i] = six;
            cx[(nmax - n) * N + i] = crx;  sx[(nmax - n) * N + i] = -six;

            double ncry = cry * c1y - siy * s1y;
            double nsiy = cry * s1y + siy * c1y;
            cry = ncry; siy = nsiy;
            cy[(nmax + n) * N + i] = cry;  sy[(nmax + n) * N + i] = siy;
            cy[(nmax - n) * N + i] = cry;  sy[(nmax - n) * N + i] = -siy;

            double ncrz = crz * c1z - siz * s1z;
            double nsiz = crz * s1z + siz * c1z;
            crz = ncrz; siz = nsiz;
            cz[n * N + i] = crz; sz[n * N + i] = siz;
        }
    }

    double qmin2 = qmin * qmin, qmax2 = qmax * qmax;
    std::vector<double> cxy(N), sxy(N);
    // Iterate hemisphere nz >= 0 (use nx>0 or (nx==0 && ny>0) when nz==0)
    for (int nx = -nmax; nx <= nmax; ++nx) {
        double kx = nx * dk;
        const double* cxp = &cx[(nmax + nx) * N];
        const double* sxp = &sx[(nmax + nx) * N];
        for (int ny = -nmax; ny <= nmax; ++ny) {
            double ky = ny * dk;
            double kxy2 = kx*kx + ky*ky;
            if (kxy2 > qmax2) continue;
            // Check if any nz in [0..nmax] falls in [qmin, qmax]
            int nz_lo = (kxy2 >= qmin2) ? 0 : (int)std::ceil(std::sqrt(qmin2 - kxy2) / dk);
            int nz_hi = (int)std::floor(std::sqrt(qmax2 - kxy2) / dk);
            if (nz_lo > nz_hi) continue;

            const double* cyp = &cy[(nmax + ny) * N];
            const double* syp = &sy[(nmax + ny) * N];
            for (int i = 0; i < N; ++i) {
                cxy[i] = cxp[i]*cyp[i] - sxp[i]*syp[i];
                sxy[i] = cxp[i]*syp[i] + sxp[i]*cyp[i];
            }
            for (int nz = nz_lo; nz <= nz_hi; ++nz) {
                if (nz == 0 && (nx < 0 || (nx == 0 && ny <= 0))) continue;
                double q = std::sqrt(kxy2 + (nz*dk)*(nz*dk));
                int b = (int)((q - qmin) / dq);
                if (b < 0 || b >= nbins) continue;
                const double* czp = &cz[nz * N];
                const double* szp = &sz[nz * N];
                double sr = 0.0, si = 0.0;
                for (int i = 0; i < N; ++i) {
                    sr += cxy[i]*czp[i] - sxy[i]*szp[i];
                    si += cxy[i]*szp[i] + sxy[i]*czp[i];
                }
                sumS[b] += (sr*sr + si*si) / N;
                cnt[b]++;
            }
        }
    }

    Sq_mean.assign(nbins, 0.0);
    for (int b = 0; b < nbins; ++b) {
        if (cnt[b] > 0) Sq_mean[b] = sumS[b] / cnt[b];
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <crys_snap.bin> <liq_snap.bin> <X_crys> [out_csv]\n", argv[0]);
        return 1;
    }
    Snapshot s_crys = read_snap(argv[1]);
    Snapshot s_liq  = read_snap(argv[2]);
    double X = std::atof(argv[3]);
    std::string out_csv = (argc >= 5) ? argv[4] : "";

    double qmin = 5.6, qmax = 8.8, dq = 0.04;
    std::vector<double> q, Stot, Sliq;
    compute_box_Sq(s_crys, qmin, qmax, dq, q, Stot);
    compute_box_Sq(s_liq,  qmin, qmax, dq, q, Sliq);

    // Subtract (1-X)*S_liq(q)
    std::vector<double> Ssub(q.size());
    for (size_t i = 0; i < q.size(); ++i) Ssub[i] = Stot[i] - (1.0 - X) * Sliq[i];

    // Find peak near 7.05 in [6.8, 7.35]
    int ib = -1; double sb = -1e9;
    for (size_t i = 0; i < q.size(); ++i) {
        if (q[i] >= 6.80 && q[i] <= 7.35 && Ssub[i] > sb) { sb = Ssub[i]; ib = (int)i; }
    }
    double s_base = 0.0;
    double half = 0.5 * sb;
    double ql = q[0], qr = q.back();
    for (int i = ib; i > 0; --i) {
        if (Ssub[i-1] <= half && Ssub[i] >= half) {
            ql = q[i-1] + (half - Ssub[i-1]) / (Ssub[i] - Ssub[i-1]) * (q[i] - q[i-1]);
            break;
        }
    }
    for (int i = ib; i + 1 < (int)q.size(); ++i) {
        if (Ssub[i] >= half && Ssub[i+1] <= half) {
            qr = q[i] + (half - Ssub[i]) / (Ssub[i+1] - Ssub[i]) * (q[i+1] - q[i]);
            break;
        }
    }
    double w111_sub = qr - ql;
    std::printf("FULLBOX_SUB X=%.4f q111=%.4f S_tot_pk=%.3f S_liq_pk=%.3f S_sub_pk=%.3f w111_sub=%.5f\n",
                X, q[ib], Stot[ib], Sliq[ib], sb, w111_sub);

    if (!out_csv.empty()) {
        FILE* fp = std::fopen(out_csv.c_str(), "w");
        std::fprintf(fp, "q,S_tot,S_liq,S_sub\n");
        for (size_t i = 0; i < q.size(); ++i)
            std::fprintf(fp, "%.4f,%.6f,%.6f,%.6f\n", q[i], Stot[i], Sliq[i], Ssub[i]);
        std::fclose(fp);
    }
    return 0;
}
