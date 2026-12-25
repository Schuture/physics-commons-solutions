// scd_verify.cpp — Independent Stochastic Cluster Dynamics (Gillespie SSA) cross-check
// Implements He et al. (2024) Eq. (2) directly on discrete integer counts N_i in finite volume Omega
// for the reduced core network (I_1..I_10, V_1..V_10, He_1..He_4, He_1..He_4 x V_1..V_6)
// and verifies: (1) MFRT vs SCD agreement at large Omega, (2) Omega-rescaling invariance (He App. B),
// (3) discrete nucleation suppression when <N> < 1, and (4) Neumann stability criterion.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double KB = 8.617333262e-5;

struct Spec { int type, he, v, i; double r, D0, Em; bool mob; };
struct Bi { int r1, r2, p1, p2; double k; }; // k already divided by Omega (and *0.5 if r1==r2)
struct Di { int src, p1, p2; double k; };
struct Sk { int src; double k; };

int main(int argc, char** argv) {
    double T = 373.0, Omega = 1e-18, total_time = 1.0, K_avg = 4.2e-8;
    int pulsed = 0, seed = 42;
    double tau_p = 1e-6, t_off = 1.0 - 1e-6;
    for (int i = 1; i < argc; ++i) {
        std::string a(argv[i]);
        auto eq = a.find('=');
        if (eq == std::string::npos) continue;
        std::string k = a.substr(0, eq), v = a.substr(eq + 1);
        if (k == "T") T = std::stod(v);
        else if (k == "Omega") Omega = std::stod(v);
        else if (k == "t_end") total_time = std::stod(v);
        else if (k == "K_avg") K_avg = std::stod(v);
        else if (k == "pulsed") pulsed = std::stoi(v);
        else if (k == "tau_p") tau_p = std::stod(v);
        else if (k == "t_off") t_off = std::stod(v);
        else if (k == "seed") seed = std::stoi(v);
    }

    double a0 = 0.287e-9, Omega_a = 0.5 * a0 * a0 * a0, rho_a = 1.0 / Omega_a;
    double rho_d = 1.5e15, k2_gb = 24.0 / (50e-6 * 50e-6), D0 = 1e-7;
    double bias_I = 1.15, xi = 0.327, fI = 0.30, fV = 0.20, he_appm = 8.8;
    int NI = 12, NV = 12, NHp = 4, NHe = 4, NVH = 6;

    auto rV = [&](int m) { return 0.5 * a0 * std::cbrt(3.0 * m / PI); };
    auto rI = [&](int n) { return 0.5 * a0 * std::cbrt(3.0 * n / PI); };
    auto rHe = [&](int p) {
        double a3 = a0 * a0 * a0;
        return 0.30e-9 + std::cbrt(3.0 / (4.0 * PI) * 0.1 * a3 * p) - std::cbrt(3.0 / (4.0 * PI) * 0.1 * a3);
    };

    std::vector<Spec> sp;
    auto iI = [&](int n) { return n - 1; };
    auto iV = [&](int m) { return NI + m - 1; };
    auto iH = [&](int p) { return NI + NV + p - 1; };
    auto iHV = [&](int p, int m) { return NI + NV + NHp + (p - 1) * NVH + m - 1; };
    for (int n = 1; n <= NI; ++n) sp.push_back({0, 0, 0, n, rI(n), n == 1 ? D0 : 0.0, n == 1 ? 0.27 : 9.99, n == 1});
    double vEm[5] = {0, 0.60, 0.62, 0.37, 0.48};
    for (int m = 1; m <= NV; ++m) sp.push_back({1, 0, m, 0, rV(m), m <= 4 ? D0 / m : 0.0, m <= 4 ? vEm[m] : 9.99, m <= 4});
    for (int p = 1; p <= NHp; ++p) sp.push_back({2, p, 0, 0, rHe(p), p <= 3 ? D0 / p : 0.0, p <= 3 ? 0.08 : 9.99, p <= 3});
    for (int p = 1; p <= NHe; ++p)
        for (int m = 1; m <= NVH; ++m)
            sp.push_back({3, p, m, 0, rV(m), 0.0, 9.99, false});
    int nsp = (int)sp.size();
    std::vector<double> D(nsp, 0.0);
    for (int i = 0; i < nsp; ++i) if (sp[i].mob) D[i] = sp[i].D0 * std::exp(-sp[i].Em / (KB * T));

    // Neumann stability criterion check (He et al. 2024 Eq. 3-5)
    double l_max = 0.0;
    for (int i = 0; i < nsp; ++i) {
        if (!sp[i].mob) continue;
        double b = (sp[i].type == 0) ? bias_I : 1.0;
        double k2 = b * rho_d + k2_gb;
        l_max = std::max(l_max, 1.0 / std::sqrt(k2)); // sqrt(D * (1/(k2*D))) = 1/sqrt(k2)
    }

    std::vector<Sk> sks;
    for (int i = 0; i < nsp; ++i) {
        if (!sp[i].mob) continue;
        double b = (sp[i].type == 0) ? bias_I : 1.0;
        sks.push_back({i, (b * rho_d + k2_gb) * D[i]});
    }
    std::vector<Bi> bis;
    for (int a = 0; a < nsp; ++a) for (int b = a; b < nsp; ++b) {
        if (!sp[a].mob && !sp[b].mob) continue;
        const auto& A = sp[a]; const auto& B = sp[b];
        if ((A.type == 0 && B.type == 2) || (A.type == 2 && B.type == 0)) continue;
        double k = 4.0 * PI * (A.r + B.r) * (D[a] + D[b]) / Omega;
        if (A.type == 0 && B.type == 0) {
            int nn = std::min(NI, A.i + B.i); // reflective cap at NI for tiny-network cross-check
            if (A.i + B.i <= NI) bis.push_back({a, b, iI(nn), -1, k});
        } else if (A.type == 0 && B.type == 1) {
            int d = B.v - A.i;
            bis.push_back({a, b, d > 0 ? iV(d) : (d < 0 ? iI(-d) : -1), -1, k});
        } else if (A.type == 0 && B.type == 3) {
            int dm = B.v - A.i;
            if (dm > 0) bis.push_back({a, b, iHV(B.he, dm), -1, k});
            else if (dm == 0) bis.push_back({a, b, iH(B.he), -1, k});
            else bis.push_back({a, b, iH(B.he), iI(-dm), k});
        } else if (A.type == 1 && B.type == 1) {
            if (A.v + B.v <= NV) bis.push_back({a, b, iV(A.v + B.v), -1, k});
        } else if (A.type == 1 && B.type == 2) {
            if (B.he <= NHe && A.v <= NVH) bis.push_back({a, b, iHV(B.he, A.v), -1, k});
        } else if (A.type == 1 && B.type == 3) {
            if (A.v + B.v <= NVH) bis.push_back({a, b, iHV(B.he, A.v + B.v), -1, k});
        } else if (A.type == 2 && B.type == 2) {
            if (A.he + B.he <= NHp) bis.push_back({a, b, iH(A.he + B.he), -1, k});
        } else if (A.type == 2 && B.type == 3) {
            if (A.he + B.he <= NHe) bis.push_back({a, b, iHV(A.he + B.he, B.v), -1, k});
        }
    }
    auto eb_V = [](int m) { return 1.73 - 2.59 * (std::pow(m, 2.0/3.0) - std::pow(m - 1, 2.0/3.0)); };
    auto eb_I = [](int n) {
        if (n == 2) return 0.83; if (n == 3) return 0.92; if (n == 4) return 1.64;
        return 3.77 - (3.77 - 0.83) * (std::pow(n, 2.0/3.0) - std::pow(n - 1, 2.0/3.0)) / (std::pow(2.0, 2.0/3.0) - 1.0);
    };
    std::vector<Di> dis;
    auto add_d = [&](int src, int p1, int p2, double eb) {
        double kp = 4.0 * PI * (sp[p1].r + sp[p2].r) * (D[p1] + D[p2]);
        double arg = -eb / (KB * T);
        if (arg > -700) dis.push_back({src, p1, p2, (kp / Omega_a) * std::exp(arg)});
    };
    for (int n = 2; n <= NI; ++n) add_d(iI(n), iI(n - 1), iI(1), eb_I(n));
    for (int m = 2; m <= NV; ++m) add_d(iV(m), iV(m - 1), iV(1), eb_V(m));
    for (int p = 2; p <= NHp; ++p) add_d(iH(p), iH(p - 1), iH(1), p == 2 ? 0.50 : 1.00);
    for (int p = 1; p <= NHe; ++p) for (int m = 1; m <= NVH; ++m) {
        if (m == 1) add_d(iHV(p, 1), iH(p), iV(1), p == 1 ? 2.30 : std::max(-5.0, std::min(5.0, eb_V(1) + 2.5 * std::log(1.0 + p))));
        else add_d(iHV(p, m), iHV(p, m - 1), iV(1), std::max(-5.0, std::min(5.0, eb_V(m) + 2.5 * std::log(1.0 + double(p) / m))));
    }

    // Insertion channels (per dpa * rho_a * Omega)
    std::vector<std::pair<int, double>> prod = {
        {iI(1), xi * (1.0 - fI)}, {iI(2), xi * fI * 0.50 / 2.0}, {iI(3), xi * fI * 0.30 / 3.0}, {iI(4), xi * fI * 0.20 / 4.0},
        {iV(1), xi * (1.0 - fV)}, {iV(2), xi * fV * 0.60 / 2.0}, {iV(3), xi * fV * 0.40 / 3.0},
        {iH(1), he_appm * 1e-6}
    };

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<int64_t> N(nsp, 0);

    double T_cyc = tau_p + t_off;
    double K_inst = pulsed ? K_avg * T_cyc / tau_p : K_avg;
    double t = 0.0;
    int64_t events = 0;

    std::vector<double> rates;
    rates.reserve(prod.size() + sks.size() + bis.size() + dis.size());

    while (t < total_time) {
        bool is_on = true;
        double t_seg_end = total_time;
        if (pulsed) {
            double cyc = std::floor(t / T_cyc);
            double tc = t - cyc * T_cyc;
            if (tc < tau_p - 1e-18) { is_on = true; t_seg_end = std::min(total_time, (cyc) * T_cyc + tau_p); }
            else { is_on = false; t_seg_end = std::min(total_time, (cyc + 1.0) * T_cyc); }
        }
        double K = is_on ? K_inst : 0.0;
        rates.clear();
        double Rtot = 0.0;
        for (auto& pr : prod) { double r = K * rho_a * Omega * pr.second; rates.push_back(r); Rtot += r; }
        for (auto& s : sks) { double r = s.k * double(N[s.src]); rates.push_back(r); Rtot += r; }
        for (auto& b : bis) {
            double r = (b.r1 == b.r2) ? (0.5 * b.k * double(N[b.r1]) * double(N[b.r1] - 1)) : (b.k * double(N[b.r1]) * double(N[b.r2]));
            rates.push_back(r); Rtot += r;
        }
        for (auto& d : dis) { double r = d.k * double(N[d.src]); rates.push_back(r); Rtot += r; }

        if (Rtot <= 0.0) { t = t_seg_end; continue; }
        double u1 = std::max(1e-300, U(rng));
        double dt = -std::log(u1) / Rtot;
        if (t + dt >= t_seg_end) { t = t_seg_end; continue; }
        t += dt;
        double target = U(rng) * Rtot;
        double acc = 0.0;
        size_t idx_sel = 0;
        for (; idx_sel < rates.size(); ++idx_sel) { acc += rates[idx_sel]; if (acc >= target) break; }
        if (idx_sel >= rates.size()) idx_sel = rates.size() - 1;

        size_t off = 0;
        if (idx_sel < prod.size()) { N[prod[idx_sel].first]++; }
        else if ((off = prod.size(), idx_sel - off) < sks.size()) { N[sks[idx_sel - off].src]--; }
        else if ((off += sks.size(), idx_sel - off) < bis.size()) {
            const auto& b = bis[idx_sel - off];
            N[b.r1]--; N[b.r2]--;
            if (b.p1 >= 0) N[b.p1]++;
            if (b.p2 >= 0) N[b.p2]++;
        } else {
            off += bis.size();
            const auto& d = dis[idx_sel - off];
            N[d.src]--; N[d.p1]++; N[d.p2]++;
        }
        events++;
    }

    int64_t N_Icl = 0, M_Icl = 0, N_Vcl = 0, M_Vcl = 0, N_HV = 0;
    for (int n = 2; n <= NI; ++n) { N_Icl += N[iI(n)]; M_Icl += n * N[iI(n)]; }
    for (int m = 2; m <= NV; ++m) { N_Vcl += N[iV(m)]; M_Vcl += m * N[iV(m)]; }
    for (int p = 1; p <= NHe; ++p) for (int m = 1; m <= NVH; ++m) N_HV += N[iHV(p, m)];
    std::cout << std::setprecision(8)
              << "T=" << T << " Omega=" << Omega << " L=" << std::cbrt(Omega) << " l_max=" << l_max
              << " neumann_ok=" << (std::cbrt(Omega) > l_max ? 1 : 0)
              << " pulsed=" << pulsed << " t=" << t << " events=" << events
              << " C_I1=" << N[iI(1)] / Omega << " C_V1=" << N[iV(1)] / Omega
              << " C_He1=" << N[iH(1)] / Omega
              << " N_Icl=" << N_Icl / Omega << " mean_Icl=" << (N_Icl ? double(M_Icl) / N_Icl : 0.0)
              << " N_Vcl=" << N_Vcl / Omega << " N_HV=" << N_HV / Omega << "\n";
    return 0;
}
