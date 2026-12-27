// Fast exact RK4 Galactic Magnetic Field Liouville backtracker using UF23Field.
// Units: position in kpc (Earth at x=-8.2, y=0, z=0), B in microgauss, R=E/(Ze) in EV (1e18 V).
// Compile: g++ -O3 -std=c++17 uf23_backtrack.cc uf23_src/UF23Field.cc -o uf23_backtrack -Iuf23_src
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "UF23Field.h"

static constexpr double PI = 3.14159265358979323846;
// kappa_L = (1e-10 T * 3.0856775814913673e19 m) / (1e18 V / 2.99792458e8 m/s)
//         = 1 / r_L(1 EV, 1 muG)[kpc] = 0.925062774... rad / (kpc * muG / EV)
static constexpr double KAPPA_L = 0.9250627743195461;
static constexpr double X_SUN = -8.2;  // kpc (Earth at negative x per UF23 README)
static constexpr double R_GAL = 30.0;  // kpc outer integration boundary (matches UF23 maxRadius)

inline Vector3 cross(const Vector3& a, const Vector3& b) {
    return Vector3(a.y * b.z - a.z * b.y,
                   a.z * b.x - a.x * b.z,
                   a.x * b.y - a.y * b.x);
}
inline double dot(const Vector3& a, const Vector3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline Vector3 norm(const Vector3& a) {
    double n = std::sqrt(dot(a, a));
    return Vector3(a.x / n, a.y / n, a.z / n);
}

// Backtrack anti-particle (sign=-1) or forward-track (+1) with RK4
template<typename FieldFn>
void trace(const FieldFn& Bfield, Vector3 x, Vector3 u, double R_EV, double ds,
           double sign, double r_max, Vector3& x_out, Vector3& u_out, double& s_tot,
           double max_s = 120.0) {
    const double c = sign * KAPPA_L / R_EV;
    const double rmax2 = r_max * r_max;
    const int max_steps = int(max_s / ds) + 100;
    s_tot = 0.0;
    for (int i = 0; i < max_steps; ++i) {
        if ((dot(x, x) >= rmax2 && s_tot > 0.0) || s_tot >= max_s - 1e-12) break;
        // Adaptive step tightening near strong disk/GC field (keeps accuracy high & fast)
        double r2 = dot(x, x);
        double h = (r2 < 25.0 && std::abs(x.z) < 2.0) ? 0.5 * ds : ds;
        if (s_tot + h > max_s) h = max_s - s_tot;

        Vector3 k1x = u;
        Vector3 k1u = cross(u, Bfield(x)) * c;

        Vector3 x2 = x + k1x * (0.5 * h);
        Vector3 u2 = u + k1u * (0.5 * h);
        Vector3 k2x = u2;
        Vector3 k2u = cross(u2, Bfield(x2)) * c;

        Vector3 x3 = x + k2x * (0.5 * h);
        Vector3 u3 = u + k2u * (0.5 * h);
        Vector3 k3x = u3;
        Vector3 k3u = cross(u3, Bfield(x3)) * c;

        Vector3 x4 = x + k3x * h;
        Vector3 u4 = u + k3u * h;
        Vector3 k4x = u4;
        Vector3 k4u = cross(u4, Bfield(x4)) * c;

        x = x + (k1x + k2x * 2.0 + k3x * 2.0 + k4x) * (h / 6.0);
        u = norm(u + (k1u + k2u * 2.0 + k3u * 2.0 + k4u) * (h / 6.0));
        s_tot += h;
    }
    x_out = x;
    u_out = u;
}

// Fibonacci sphere unit vectors (quasi-uniform, equal-area)
std::vector<Vector3> fib_sphere(int N) {
    const double ga = PI * (3.0 - std::sqrt(5.0));
    std::vector<Vector3> v(N);
    for (int i = 0; i < N; ++i) {
        double z = 1.0 - 2.0 * (i + 0.5) / N;
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        double phi = ga * i;
        v[i] = Vector3(r * std::cos(phi), r * std::sin(phi), z);
    }
    return v;
}

void run_tests() {
    UF23Field base(UF23Field::base, 30.0);
    Vector3 btest = base(Vector3(1.0, 3.0, 2.0));
    std::printf("[Test 1] UF23::base(1,3,2) = (%.4f, %.4f, %.4f) muG (README: -1.7697, 0.8571, 0.6636)\n",
                btest.x, btest.y, btest.z);

    // Test 2: Exact uniform field cyclotron deflection
    auto Buni = [](const Vector3&) { return Vector3(0.0, 0.0, 1.0); };
    Vector3 x0(0.0, 0.0, 0.0), u0(1.0, 0.0, 0.0), xf, uf;
    double st = 0.0;
    trace(Buni, x0, u0, 20.0, 0.05, -1.0, 10.0, xf, uf, st);
    double ang_num = std::acos(std::max(-1.0, std::min(1.0, dot(u0, uf))));
    double ang_ex = KAPPA_L * 1.0 * st / 20.0;
    std::printf("[Test 2] Uniform B cyclotron: num=%.9f rad, exact=%.9f rad, rel_err=%.2e\n",
                ang_num, ang_ex, std::abs(ang_num - ang_ex) / ang_ex);

    // Test 3: Forward-backward round-trip in UF23::base at R=10 EV (l=120, b=30)
    double l = 120.0 * PI / 180.0, b = 30.0 * PI / 180.0;
    Vector3 xsun(X_SUN, 0.0, 0.0);
    Vector3 uobs(std::cos(b)*std::cos(l), std::cos(b)*std::sin(l), std::sin(b));
    trace(base, xsun, uobs, 10.0, 0.025, -1.0, R_GAL, xf, uf, st);
    double defl_deg = std::acos(std::max(-1.0, std::min(1.0, dot(uobs, uf)))) * 180.0 / PI;
    Vector3 xr, ur;
    double sr = 0.0;
    // Reverse from (xf, -uf) with +1 charge for exact path length st: should return to xsun!
    trace(base, xf, uf * (-1.0), 10.0, 0.025, +1.0, 100.0, xr, ur, sr, st);
    double dist_sun = std::sqrt(dot(xr - xsun, xr - xsun));
    double ang_rt = std::acos(std::max(-1.0, std::min(1.0, dot(ur * (-1.0), uobs)))) * 180.0 / PI;
    std::printf("[Test 3] Round-trip R=10 EV (defl=%.2f deg): path=%.4f/%.4f kpc, miss_dist_to_Sun=%.3e kpc, ang_err=%.3e deg\n",
                defl_deg, st, sr, dist_sun, ang_rt);

    // Check R_GAL boundary convergence (20 kpc vs 30 kpc) on 64 directions at R=5 EV
    auto dirs = fib_sphere(64);
    std::vector<Vector3> ref30(64);
    double max_rg = 0.0, mean_rg = 0.0;
    for (int i = 0; i < 64; ++i) {
        Vector3 x20, u20, x30;
        double s20, s30;
        trace(base, xsun, dirs[i], 5.0, 0.05, -1.0, 20.0, x20, u20, s20);
        trace(base, xsun, dirs[i], 5.0, 0.05, -1.0, 30.0, x30, ref30[i], s30);
        double ang = std::acos(std::max(-1.0, std::min(1.0, dot(u20, ref30[i])))) * 180.0 / PI;
        max_rg = std::max(max_rg, ang);
        mean_rg += ang;
    }
    std::printf("[Test 3b] Boundary conv R=5 EV (R_GAL=20 vs 30 kpc): mean_err=%.4f deg, max_err=%.4f deg\n",
                mean_rg / 64.0, max_rg);

    // Test 4: Step-size convergence on 64 directions at R=5 EV
    std::vector<Vector3> ref(64);
    for (int i = 0; i < 64; ++i) {
        trace(base, xsun, dirs[i], 5.0, 0.0125, -1.0, R_GAL, xf, ref[i], st);
    }
    for (double ds : {0.2, 0.1, 0.05, 0.025}) {
        double max_ang = 0.0, mean_ang = 0.0;
        for (int i = 0; i < 64; ++i) {
            trace(base, xsun, dirs[i], 5.0, ds, -1.0, R_GAL, xf, uf, st);
            double ang = std::acos(std::max(-1.0, std::min(1.0, dot(uf, ref[i])))) * 180.0 / PI;
            max_ang = std::max(max_ang, ang);
            mean_ang += ang;
        }
        std::printf("[Test 4] Step conv R=5 EV ds=%.4f kpc: mean_err=%.4f deg, max_err=%.4f deg\n",
                    ds, mean_ang / 64.0, max_ang);
    }
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::strcmp(argv[1], "--test") == 0) {
        run_tests();
        return 0;
    }
    if (argc < 5) {
        std::cerr << "Usage: uf23_backtrack <model> <N_pix> <ds_kpc> <out_bin> [R1 R2 ...]\n";
        return 1;
    }
    std::string model = argv[1];
    int N = std::atoi(argv[2]);
    double ds = std::atof(argv[3]);
    std::string out_path = argv[4];
    std::vector<double> Rlist;
    for (int i = 5; i < argc; ++i) Rlist.push_back(std::atof(argv[i]));
    if (Rlist.empty()) Rlist = {2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0};

    UF23Field gmf(model, 30.0);
    auto dirs = fib_sphere(N);
    Vector3 xsun(X_SUN, 0.0, 0.0);
    // Binary format: int32 N, int32 nR, float64 R[nR], float32 u_eg[nR * N * 3]
    std::ofstream f(out_path, std::ios::binary);
    int32_t n32 = N, nr32 = int32_t(Rlist.size());
    f.write(reinterpret_cast<const char*>(&n32), sizeof(int32_t));
    f.write(reinterpret_cast<const char*>(&nr32), sizeof(int32_t));
    f.write(reinterpret_cast<const char*>(Rlist.data()), sizeof(double) * nr32);

    std::vector<float> buf(N * 3);
    for (double R : Rlist) {
        double mean_defl = 0.0;
        for (int i = 0; i < N; ++i) {
            Vector3 xf, uf;
            double st = 0.0;
            trace(gmf, xsun, dirs[i], R, ds, -1.0, R_GAL, xf, uf, st);
            buf[3*i + 0] = float(uf.x);
            buf[3*i + 1] = float(uf.y);
            buf[3*i + 2] = float(uf.z);
            mean_defl += std::acos(std::max(-1.0, std::min(1.0, dot(dirs[i], uf)))) * 180.0 / PI;
        }
        f.write(reinterpret_cast<const char*>(buf.data()), sizeof(float) * buf.size());
        std::printf("  [%s] R=%5.1f EV: mean_defl=%.2f deg\n", model.c_str(), R, mean_defl / N);
    }
    f.close();
    return 0;
}
