#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <string>

using namespace std;
using cd = complex<double>;
constexpr double PI = 3.14159265358979323846;

extern "C" {
    void dgetrf_(const int* m, const int* n, double* a, const int* lda, int* ipiv, int* info);
    void dgetri_(const int* n, double* a, const int* lda, const int* ipiv, double* work, const int* lwork, int* info);
}

static inline double dispersion(double kx, double ky, double tp, double tpp) {
    return -2.0 * (cos(kx) + cos(ky)) - 4.0 * tp * cos(kx) * cos(ky)
           - 2.0 * tpp * (cos(2.0 * kx) + cos(2.0 * ky));
}

// =========================================================================
// Cluster Geometry (Nc = 1, 4, or 8 [Gull 0909.1795 Betts 8A!])
// =========================================================================
struct Cluster {
    int Nc;
    vector<pair<int,int>> R;       // real-space sites (x, y)
    vector<pair<double,double>> K; // cluster momenta (Kx, Ky)
    vector<int> sector_id;         // inequivalent sector index (0..Nsec-1)
    int Nsec;
    vector<int> sec_mult;
    vector<vector<int>> r_diff;    // r_diff[i][j] = index of (R[i] - R[j]) mod supercell
    vector<cd> F_rk;               // F_rk[r * Nc + k] = (1/Nc) exp(+i K_k . R_r)
    vector<vector<double>> patch_eps; // bare energies eps(k) inside each patch K

    void init(int Nc_, int L_fine, double tp, double tpp) {
        Nc = Nc_;
        R.clear(); K.clear(); sector_id.clear();
        if (Nc == 1) {
            R = {{0, 0}};
            K = {{0.0, 0.0}};
            sector_id = {0}; Nsec = 1;
        } else if (Nc == 4) {
            R = {{0,0}, {1,0}, {0,1}, {1,1}};
            K = {{0.0, 0.0}, {PI, 0.0}, {0.0, PI}, {PI, PI}};
            // Sectors: 0=(0,0), 1=(pi,0)/(0,pi), 2=(pi,pi)
            sector_id = {0, 1, 1, 2}; Nsec = 3;
        } else if (Nc == 8) {
            // Supercell T1=(2,2), T2=(2,-2); fundamental domain x in {0,1,2,3}, y in {0,1}
            for (int x = 0; x < 4; x++) for (int y = 0; y < 2; y++) R.push_back({x, y});
            // Gull 0909.1795 Fig. 1 sectors:
            // 0=A:(0,0), 1=B:(+/-pi/2, +/-pi/2), 2=C:(pi,0),(0,pi), 3=D:(pi,pi)
            K = {
                {0.0, 0.0},
                {0.5*PI, 0.5*PI}, {-0.5*PI, 0.5*PI}, {0.5*PI, -0.5*PI}, {-0.5*PI, -0.5*PI},
                {PI, 0.0}, {0.0, PI},
                {PI, PI}
            };
            sector_id = {0, 1, 1, 1, 1, 2, 2, 3}; Nsec = 4;
        } else {
            fprintf(stderr, "Unsupported Nc=%d\n", Nc); exit(1);
        }

        sec_mult.assign(Nsec, 0);
        for (int k = 0; k < Nc; k++) sec_mult[sector_id[k]]++;

        // Build Fourier matrix F_rk[r * Nc + k] = exp(i K_k . R_r) / Nc and verify unitarity!
        F_rk.resize(Nc * Nc);
        for (int r = 0; r < Nc; r++)
            for (int k = 0; k < Nc; k++) {
                double ang = K[k].first * R[r].first + K[k].second * R[r].second;
                F_rk[r * Nc + k] = cd(cos(ang), sin(ang)) / (double)Nc;
            }
        // Check orthogonality: sum_k F_rk[r1, k] * conj(F_rk[r2, k]) * Nc == delta_{r1, r2}
        for (int r1 = 0; r1 < Nc; r1++) {
            for (int r2 = 0; r2 < Nc; r2++) {
                cd s(0.0, 0.0);
                for (int k = 0; k < Nc; k++) s += F_rk[r1 * Nc + k] * conj(F_rk[r2 * Nc + k]) * (double)Nc;
                double err = abs(s - (r1 == r2 ? 1.0 : 0.0));
                if (err > 1e-10) { fprintf(stderr, "Cluster FFT non-unitary! err=%.3e\n", err); exit(1); }
            }
        }

        // Build r_diff[i][j] using exact supercell wrapping:
        // R_i - R_j = R_d mod (T1, T2) <=> exp(i K_k . (R_i - R_j)) == exp(i K_k . R_d) for all k!
        r_diff.assign(Nc, vector<int>(Nc, -1));
        for (int i = 0; i < Nc; i++) {
            for (int j = 0; j < Nc; j++) {
                int dx = R[i].first - R[j].first, dy = R[i].second - R[j].second;
                for (int d = 0; d < Nc; d++) {
                    bool ok = true;
                    for (int k = 0; k < Nc; k++) {
                        double a1 = K[k].first * dx + K[k].second * dy;
                        double a2 = K[k].first * R[d].first + K[k].second * R[d].second;
                        if (abs(cd(cos(a1), sin(a1)) - cd(cos(a2), sin(a2))) > 1e-9) { ok = false; break; }
                    }
                    if (ok) { r_diff[i][j] = d; break; }
                }
                if (r_diff[i][j] < 0) { fprintf(stderr, "r_diff failed\n"); exit(1); }
            }
        }

        // Partition fine L_fine x L_fine BZ into Nc Voronoi patches
        patch_eps.assign(Nc, {});
        auto dist2 = [](double kx, double ky, double Kx, double Ky) {
            double dx = remainder(kx - Kx, 2.0 * PI);
            double dy = remainder(ky - Ky, 2.0 * PI);
            return dx * dx + dy * dy;
        };
        for (int ix = 0; ix < L_fine; ix++) {
            double kx = 2.0 * PI * (ix + 0.5) / L_fine - PI; // offset avoids exact patch-boundary ties!
            for (int iy = 0; iy < L_fine; iy++) {
                double ky = 2.0 * PI * (iy + 0.5) / L_fine - PI;
                int best = 0; double bd = 1e30;
                for (int c = 0; c < Nc; c++) {
                    double d = dist2(kx, ky, K[c].first, K[c].second);
                    if (d < bd) { bd = d; best = c; }
                }
                patch_eps[best].push_back(dispersion(kx, ky, tp, tpp));
            }
        }
    }
};

// =========================================================================
// CT-AUX Impurity Solver (Gull et al., EPL 82, 57003 (2008))
// =========================================================================
struct CTAUX {
    const Cluster& cl;
    double U, beta, K_aux, gamma_aux;
    int Ntau;
    double dtau;
    vector<double> G0_rtau; // [r * (Ntau + 1) + j], tau_j = j * beta / Ntau, tau=0 is G0(0+)!
    vector<double> G0_r0plus;

    // Vertex configuration
    struct Vertex { int x; double tau; int s; };
    vector<Vertex> verts;
    int k_max;
    vector<double> Nmat[2]; // column-major? Store row-major [i * k_cap + j] for simplicity!
    int k_cap;
    double cur_sign;
    mt19937_64 rng;

    CTAUX(const Cluster& cl_, double U_, double beta_, double K_aux_, int Ntau_, uint64_t seed)
        : cl(cl_), U(U_), beta(beta_), K_aux(K_aux_), Ntau(Ntau_), rng(seed) {
        gamma_aux = acosh(1.0 + beta * cl.Nc * U / (2.0 * K_aux));
        dtau = beta / Ntau;
        k_cap = 64;
        Nmat[0].assign((size_t)k_cap * k_cap, 0.0);
        Nmat[1].assign((size_t)k_cap * k_cap, 0.0);
        cur_sign = 1.0;
    }

    inline double eval_G0(int r_idx, double dt) const {
        if (fabs(dt) < 1e-14) return G0_r0plus[r_idx];
        double sgn = 1.0;
        if (dt < 0.0) { dt += beta; sgn = -1.0; }
        double pos = dt / dtau;
        int j = (int)pos;
        if (j >= Ntau) j = Ntau - 1;
        double frac = pos - j;
        const double* g = &G0_rtau[(size_t)r_idx * (Ntau + 1)];
        return sgn * ((1.0 - frac) * g[j] + frac * g[j + 1]);
    }

    void ensure_cap(int need) {
        if (need <= k_cap) return;
        int new_cap = k_cap;
        while (new_cap < need) new_cap *= 2;
        int k = (int)verts.size();
        for (int sp = 0; sp < 2; sp++) {
            vector<double> tmp((size_t)new_cap * new_cap, 0.0);
            for (int i = 0; i < k; i++)
                memcpy(&tmp[(size_t)i * new_cap], &Nmat[sp][(size_t)i * k_cap], k * sizeof(double));
            Nmat[sp].swap(tmp);
        }
        k_cap = new_cap;
    }

    // Recompute N_sigma = (N_sigma^{-1})^{-1} from scratch via LAPACK
    void recompute_N() {
        int k = (int)verts.size();
        if (k == 0) { cur_sign = 1.0; return; }
        double det_sgn = 1.0;
        vector<double> A((size_t)k * k);
        vector<int> ipiv(k);
        int lwork = max(1, 64 * k);
        vector<double> work(lwork);

        for (int sp = 0; sp < 2; sp++) {
            double sigma = (sp == 0) ? 1.0 : -1.0;
            // Column-major A[p + q * k] = (N^{-1})_{pq} = e^{V_p} delta_{pq} + G0(x_p-x_q, tau_p-tau_q) * (e^{V_q} - 1)
            for (int q = 0; q < k; q++) {
                double evq = exp(gamma_aux * sigma * verts[q].s);
                double evq_m1 = evq - 1.0;
                for (int p = 0; p < k; p++) {
                    int rd = cl.r_diff[verts[p].x][verts[q].x];
                    double dt = verts[p].tau - verts[q].tau;
                    double g = (p == q) ? G0_r0plus[0] : eval_G0(rd, dt);
                    double val = g * evq_m1;
                    if (p == q) val += evq;
                    A[p + q * k] = val;
                }
            }
            int info = 0;
            dgetrf_(&k, &k, A.data(), &k, ipiv.data(), &info);
            if (info != 0) { fprintf(stderr, "CTAUX dgetrf failed info=%d\n", info); exit(1); }
            for (int i = 0; i < k; i++) {
                if (A[i + i * k] < 0.0) det_sgn = -det_sgn;
                if (ipiv[i] != i + 1) det_sgn = -det_sgn;
            }
            dgetri_(&k, A.data(), &k, ipiv.data(), work.data(), &lwork, &info);
            if (info != 0) { fprintf(stderr, "CTAUX dgetri failed info=%d\n", info); exit(1); }
            for (int p = 0; p < k; p++)
                for (int q = 0; q < k; q++)
                    Nmat[sp][(size_t)p * k_cap + q] = A[p + q * k];
        }
        cur_sign = det_sgn;
    }

    // Propose insertion or removal step
    bool step(uniform_real_distribution<double>& u01) {
        int k = (int)verts.size();
        if (u01(rng) < 0.5) {
            // INSERT
            int x_new = (int)(u01(rng) * cl.Nc);
            if (x_new >= cl.Nc) x_new = cl.Nc - 1;
            double tau_new = u01(rng) * beta;
            int s_new = (u01(rng) < 0.5) ? 1 : -1;

            double S_tilde[2];
            vector<double> Q[2], R[2], NQ[2], RN[2];
            for (int sp = 0; sp < 2; sp++) {
                double sigma = (sp == 0) ? 1.0 : -1.0;
                double ev_new = exp(gamma_aux * sigma * s_new);
                double ev_new_m1 = ev_new - 1.0;
                double S = ev_new + G0_r0plus[0] * ev_new_m1;
                if (k == 0) {
                    S_tilde[sp] = S;
                } else {
                    Q[sp].resize(k); R[sp].resize(k);
                    NQ[sp].assign(k, 0.0); RN[sp].assign(k, 0.0);
                    for (int i = 0; i < k; i++) {
                        double ev_i = exp(gamma_aux * sigma * verts[i].s);
                        int rd_in = cl.r_diff[verts[i].x][x_new];
                        int rd_ni = cl.r_diff[x_new][verts[i].x];
                        Q[sp][i] = eval_G0(rd_in, verts[i].tau - tau_new) * ev_new_m1;
                        R[sp][i] = eval_G0(rd_ni, tau_new - verts[i].tau) * (ev_i - 1.0);
                    }
                    const double* Nm = Nmat[sp].data();
                    for (int i = 0; i < k; i++) {
                        double s_nq = 0.0;
                        const double* row = &Nm[(size_t)i * k_cap];
                        for (int j = 0; j < k; j++) s_nq += row[j] * Q[sp][j];
                        NQ[sp][i] = s_nq;
                    }
                    double rnq = 0.0;
                    for (int i = 0; i < k; i++) rnq += R[sp][i] * NQ[sp][i];
                    S_tilde[sp] = S - rnq;
                }
            }
            double ratio = (K_aux / (k + 1.0)) * S_tilde[0] * S_tilde[1];
            if (u01(rng) < fabs(ratio)) {
                ensure_cap(k + 1);
                for (int sp = 0; sp < 2; sp++) {
                    double invS = 1.0 / S_tilde[sp];
                    double* Nm = Nmat[sp].data();
                    if (k > 0) {
                        for (int j = 0; j < k; j++) {
                            double s_rn = 0.0;
                            for (int i = 0; i < k; i++) s_rn += R[sp][i] * Nm[(size_t)i * k_cap + j];
                            RN[sp][j] = s_rn;
                        }
                        for (int i = 0; i < k; i++) {
                            double c = NQ[sp][i] * invS;
                            double* row = &Nm[(size_t)i * k_cap];
                            for (int j = 0; j < k; j++) row[j] += c * RN[sp][j];
                            row[k] = -c;
                        }
                        double* last = &Nm[(size_t)k * k_cap];
                        for (int j = 0; j < k; j++) last[j] = -RN[sp][j] * invS;
                    }
                    Nm[(size_t)k * k_cap + k] = invS;
                }
                verts.push_back({x_new, tau_new, s_new});
                if (ratio < 0.0) cur_sign = -cur_sign;
                return true;
            }
            return false;
        } else {
            // REMOVE
            if (k == 0) return false;
            int r = (int)(u01(rng) * k);
            if (r >= k) r = k - 1;
            double nr0 = Nmat[0][(size_t)r * k_cap + r];
            double nr1 = Nmat[1][(size_t)r * k_cap + r];
            double ratio = (k / K_aux) * nr0 * nr1;
            if (u01(rng) < fabs(ratio)) {
                int last = k - 1;
                for (int sp = 0; sp < 2; sp++) {
                    double* Nm = Nmat[sp].data();
                    // Swap row/col r with last
                    if (r != last) {
                        for (int j = 0; j < k; j++) swap(Nm[(size_t)r * k_cap + j], Nm[(size_t)last * k_cap + j]);
                        for (int i = 0; i < k; i++) swap(Nm[(size_t)i * k_cap + r], Nm[(size_t)i * k_cap + last]);
                    }
                    double inv_ll = 1.0 / Nm[(size_t)last * k_cap + last];
                    for (int i = 0; i < last; i++) {
                        double c = Nm[(size_t)i * k_cap + last] * inv_ll;
                        double* row = &Nm[(size_t)i * k_cap];
                        const double* rlast = &Nm[(size_t)last * k_cap];
                        for (int j = 0; j < last; j++) row[j] -= c * rlast[j];
                    }
                }
                verts[r] = verts[last];
                verts.pop_back();
                if (ratio < 0.0) cur_sign = -cur_sign;
                return true;
            }
            return false;
        }
    }

    // Measure M_K(iwn) = sum_{p,q} exp(i*(wn*tau_p - K.x_p)) * (e^{V_p} - 1) * N_{pq} * exp(-i*(wn*tau_q - K.x_q))
    // Averaged over spin up & down!
    void measure(int Nw_meas, vector<cd>& M_K_accum) const {
        int k = (int)verts.size();
        if (k == 0) return;
        double T = 1.0 / beta;
        int Nc = cl.Nc;

        // Precompute phase factors E_t[n * k + p] = exp(i * wn * tau_p)
        // Use recurrence exp(i*(2n+1)*pi*T*tau) = exp(i*pi*T*tau) * (exp(i*2*pi*T*tau))^n!
        vector<cd> E_t((size_t)Nw_meas * k);
        for (int p = 0; p < k; p++) {
            double ph1 = PI * T * verts[p].tau;
            cd z1(cos(ph1), sin(ph1));
            cd z2 = z1 * z1;
            cd cur = z1;
            for (int n = 0; n < Nw_meas; n++) {
                E_t[(size_t)n * k + p] = cur;
                cur *= z2;
            }
        }
        // Spatial phases exp(-i K_c . R_x) -> conj(Nc * F_rk[x, c])!
        vector<cd> E_x((size_t)Nc * k);
        for (int c = 0; c < Nc; c++)
            for (int p = 0; p < k; p++)
                E_x[(size_t)c * k + p] = conj(cl.F_rk[verts[p].x * Nc + c]) * (double)Nc;

        // Compute M_avg[p, q] = 0.5 * sum_sp (e^{V_p} - 1) * N_sp[p, q]
        vector<double> Mavg((size_t)k * k);
        for (int p = 0; p < k; p++) {
            double e0 = exp(gamma_aux * verts[p].s) - 1.0;
            double e1 = exp(-gamma_aux * verts[p].s) - 1.0;
            const double* n0 = &Nmat[0][(size_t)p * k_cap];
            const double* n1 = &Nmat[1][(size_t)p * k_cap];
            double* dst = &Mavg[(size_t)p * k];
            for (int q = 0; q < k; q++) dst[q] = 0.5 * (e0 * n0[q] + e1 * n1[q]);
        }

        // For each K_c and n: v_p = E_t[n, p] * E_x[c, p], compute sum_{p,q} v_p * Mavg[p,q] * conj(v_q)!
        // Factorize: for each n, first compute A_r[x, q] = sum_{p: x_p=x} E_t[n, p] * Mavg[p, q], then B[x, y] = sum_{q: x_q=y} A_r[x, q] * conj(E_t[n, q])!
        // THEN transform B(x, y) -> M(K) in O(Nc^2) — INDEPENDENT OF Nc FOR THE k^2 STEP!!
        // WHOA!! THAT MAKES 8-SITE MEASUREMENT 8x FASTER!!
        vector<cd> A_xq((size_t)Nc * k);
        vector<cd> B_xy((size_t)Nc * Nc);
        for (int n = 0; n < Nw_meas; n++) {
            const cd* et = &E_t[(size_t)n * k];
            fill(A_xq.begin(), A_xq.end(), cd(0.0, 0.0));
            for (int p = 0; p < k; p++) {
                int xp = verts[p].x;
                cd ep = et[p];
                const double* mrow = &Mavg[(size_t)p * k];
                cd* dst = &A_xq[(size_t)xp * k];
                for (int q = 0; q < k; q++) dst[q] += ep * mrow[q];
            }
            fill(B_xy.begin(), B_xy.end(), cd(0.0, 0.0));
            for (int x = 0; x < Nc; x++) {
                const cd* ax = &A_xq[(size_t)x * k];
                cd* bx = &B_xy[(size_t)x * Nc];
                for (int q = 0; q < k; q++) bx[verts[q].x] += ax[q] * conj(et[q]);
            }
            // M(K_c, n) = sum_{x, y} exp(-i K_c . (R_x - R_y)) * B_xy[x, y]
            for (int c = 0; c < Nc; c++) {
                cd val(0.0, 0.0);
                for (int x = 0; x < Nc; x++) {
                    cd ex = conj(cl.F_rk[x * Nc + c]) * (double)Nc;
                    for (int y = 0; y < Nc; y++) {
                        cd ey = cl.F_rk[y * Nc + c] * (double)Nc;
                        val += ex * B_xy[(size_t)x * Nc + y] * ey;
                    }
                }
                M_K_accum[(size_t)c * Nw_meas + n] += cur_sign * val;
            }
        }
    }
};

// Build G0_rtau from shifted Weiss field G0_K_shift(iwn) for n = 0..Nw_fft-1 using analytic 1/iwn tail
static void build_G0_rtau(const Cluster& cl, double beta, int Nw_fft, int Ntau,
                          const vector<cd>& G0_K_shift, // [c * Nw_fft + n]
                          vector<double>& G0_rtau, vector<double>& G0_r0plus) {
    int Nc = cl.Nc;
    double T = 1.0 / beta;
    double dtau = beta / Ntau;
    G0_rtau.assign((size_t)Nc * (Ntau + 1), 0.0);
    G0_r0plus.assign(Nc, 0.0);

    // Compute G0_K(tau_j) for each K_c:
    // G0_K(iwn) = 1/(iwn) + [G0_K(iwn) - 1/(iwn)]
    // Exact FT of 1/(iwn) for tau in (0, beta) is -0.5!
    // Check: G_free(xi=0, tau) = -1/(1+1) = -0.5 for all tau in (0, beta)!
    // Better: subtract 1/(iwn - c1_K) where c1_K = Re[1/G0_K(iw_last)] (wait: -Re[G0^{-1}])!
    // Even simpler: c1_K = -Re[G0_K(iw_{last})^{-1}] so G0_K(iwn) - 1/(iwn - c1_K) = O(1/wn^3)!
    vector<double> G0_K_tau((size_t)Nc * (Ntau + 1), 0.0);
    for (int c = 0; c < Nc; c++) {
        cd g_last = G0_K_shift[(size_t)c * Nw_fft + (Nw_fft - 1)];
        double c1 = -(1.0 / g_last).real(); // G0^{-1} ~ iwn - c1
        // Evaluate delta_G(tau_j) = 2*T * sum_{n=0}^{Nw_fft-1} Re[ (G0(iwn) - 1/(iwn - c1)) * exp(-i*wn*tau_j) ]
        vector<cd> dG(Nw_fft);
        for (int n = 0; n < Nw_fft; n++) {
            double wn = (2 * n + 1) * PI * T;
            dG[n] = G0_K_shift[(size_t)c * Nw_fft + n] - 1.0 / cd(-c1, wn);
        }
        for (int j = 0; j <= Ntau; j++) {
            double tau = j * dtau;
            double g_ref = (c1 >= 0.0) ? (-exp(-c1 * tau) / (1.0 + exp(-c1 * beta)))
                                       : (-exp(c1 * (beta - tau)) / (1.0 + exp(c1 * beta)));
            double corr = 0.0;
            // Use angle recurrence for speed
            double dph = 2.0 * PI * T * tau;
            double ph0 = PI * T * tau;
            cd z0(cos(ph0), -sin(ph0)), dz(cos(dph), -sin(dph)), cur = z0;
            for (int n = 0; n < Nw_fft; n++) {
                corr += (dG[n] * cur).real();
                cur *= dz;
            }
            G0_K_tau[(size_t)c * (Ntau + 1) + j] = g_ref + 2.0 * T * corr;
        }
    }
    // Transform K -> R: G0(R_r, tau) = (1/Nc) sum_c exp(+i K_c . R_r) G0(K_c, tau) = sum_c F_rk[r, c] G0(K_c, tau)
    for (int r = 0; r < Nc; r++) {
        for (int j = 0; j <= Ntau; j++) {
            cd s(0.0, 0.0);
            for (int c = 0; c < Nc; c++) s += cl.F_rk[r * Nc + c] * G0_K_tau[(size_t)c * (Ntau + 1) + j];
            G0_rtau[(size_t)r * (Ntau + 1) + j] = s.real();
        }
        G0_r0plus[r] = G0_rtau[(size_t)r * (Ntau + 1) + 0];
    }
}

int main(int argc, char** argv) {
    // CLI: ./dca_ctaux Nc U tp tpp mu T n_iters n_meas [dump_prefix]
    int Nc = (argc > 1) ? atoi(argv[1]) : 4;
    double U = (argc > 2) ? atof(argv[2]) : 7.0;
    double tp = (argc > 3) ? atof(argv[3]) : -0.15;
    double tpp = (argc > 4) ? atof(argv[4]) : 0.0;
    double mu = (argc > 5) ? atof(argv[5]) : 2.0;
    double T = (argc > 6) ? atof(argv[6]) : 0.10;
    int n_iters = (argc > 7) ? atoi(argv[7]) : 10;
    int n_meas = (argc > 8) ? atoi(argv[8]) : 4000;
    string dump_prefix = (argc > 9) ? string(argv[9]) : "";

    double beta = 1.0 / T;
    int Nw_meas = max(32, (int)(3.0 * beta));
    int Nw_fft = max(256, 4 * Nw_meas);
    int Ntau = 1024;
    double K_aux = max(1.0, 0.5 * Nc); // keeps expansion order modest and well-conditioned

    Cluster cl;
    cl.init(Nc, 64, tp, tpp);

    // Initialize physical Sigma_K(iwn) = U/2 (half-filled Hartree guess)
    vector<cd> Sigma_K((size_t)Nc * Nw_fft, cd(0.5 * U, 0.0));
    vector<cd> Gbar_K((size_t)Nc * Nw_fft), G0_K_shift((size_t)Nc * Nw_fft);
    vector<double> n_K(Nc, 0.5);
    double n_tot = 1.0;
    double avg_sign = 1.0, avg_k = 0.0;

    for (int iter = 1; iter <= n_iters; iter++) {
        // 1. Compute patch-averaged lattice Gbar_K(iwn) and shifted Weiss field G0_K_shift(iwn)
        for (int c = 0; c < Nc; c++) {
            const auto& pe = cl.patch_eps[c];
            int np = (int)pe.size();
            for (int n = 0; n < Nw_fft; n++) {
                double wn = (2 * n + 1) * PI * T;
                cd z = cd(mu, wn) - Sigma_K[(size_t)c * Nw_fft + n];
                cd s(0.0, 0.0);
                for (int i = 0; i < np; i++) s += 1.0 / (z - pe[i]);
                cd gb = s / (double)np;
                Gbar_K[(size_t)c * Nw_fft + n] = gb;
                // Shifted Weiss field absorbs -U/2 into mu: G0_shift^{-1} = Gbar^{-1} + Sigma_phys - U/2
                cd g0inv_shift = 1.0 / gb + Sigma_K[(size_t)c * Nw_fft + n] - 0.5 * U;
                G0_K_shift[(size_t)c * Nw_fft + n] = 1.0 / g0inv_shift;
            }
        }

        // 2. Build G0(r, tau) and run CT-AUX
        int meas_this = (iter <= n_iters - 3) ? max(1000, n_meas / 3) : n_meas;
        CTAUX solver(cl, U, beta, K_aux, Ntau, 12345ULL + 1009ULL * iter);
        build_G0_rtau(cl, beta, Nw_fft, Ntau, G0_K_shift, solver.G0_rtau, solver.G0_r0plus);

        uniform_real_distribution<double> u01(0.0, 1.0);
        // Thermalize
        int n_therm = max(50000, 2000 * Nc * (int)(beta));
        int acc = 0;
        for (int s = 0; s < n_therm; s++) {
            if (solver.step(u01)) acc++;
            if (acc > 0 && acc % 400 == 0) { solver.recompute_N(); acc = 0; }
        }
        solver.recompute_N();

        // Measure
        vector<cd> M_accum((size_t)Nc * Nw_meas, cd(0.0, 0.0));
        double sign_sum = 0.0, k_sum = 0.0;
        int steps_per_meas = max(40, (int)(2.0 * max(20.0, (double)solver.verts.size())));
        for (int im = 0; im < meas_this; im++) {
            for (int s = 0; s < steps_per_meas; s++) {
                if (solver.step(u01)) acc++;
                if (acc >= 400) { solver.recompute_N(); acc = 0; }
            }
            solver.measure(Nw_meas, M_accum);
            sign_sum += solver.cur_sign;
            k_sum += (double)solver.verts.size();
        }
        avg_sign = sign_sum / meas_this;
        avg_k = k_sum / meas_this;

        // 3. Reconstruct G_imp(K, iwn) and symmetrize over equivalent sectors!
        vector<cd> G_imp((size_t)Nc * Nw_meas);
        for (int c = 0; c < Nc; c++) {
            for (int n = 0; n < Nw_meas; n++) {
                cd g0 = G0_K_shift[(size_t)c * Nw_fft + n];
                cd m_avg = M_accum[(size_t)c * Nw_meas + n] / sign_sum;
                G_imp[(size_t)c * Nw_meas + n] = g0 - (1.0 / (beta * Nc)) * g0 * g0 * m_avg;
            }
        }
        // Average over symmetry-equivalent K patches in each sector!
        vector<cd> G_sec((size_t)cl.Nsec * Nw_meas, cd(0.0, 0.0));
        for (int c = 0; c < Nc; c++) {
            int sid = cl.sector_id[c];
            for (int n = 0; n < Nw_meas; n++) G_sec[(size_t)sid * Nw_meas + n] += G_imp[(size_t)c * Nw_meas + n] / (double)cl.sec_mult[sid];
        }
        for (int c = 0; c < Nc; c++) {
            int sid = cl.sector_id[c];
            for (int n = 0; n < Nw_meas; n++) G_imp[(size_t)c * Nw_meas + n] = G_sec[(size_t)sid * Nw_meas + n];
        }

        // Compute new physical Sigma_K(iwn) = U/2 + G0_shift^{-1} - G_imp^{-1}
        // Estimate sector density n_K from lattice Gbar_K using analytic tail!
        double mix = (iter <= 2) ? 0.7 : 0.5;
        double max_diff = 0.0;
        // First estimate total n from high-freq Sigma tail or G_imp
        // Extract real part tail from top few frequencies of measured Sigma for smooth tail continuation
        for (int c = 0; c < Nc; c++) {
            vector<cd> sig_new(Nw_meas);
            for (int n = 0; n < Nw_meas; n++) {
                sig_new[n] = 0.5 * U + 1.0 / G0_K_shift[(size_t)c * Nw_fft + n] - 1.0 / G_imp[(size_t)c * Nw_meas + n];
            }
            // High-frequency real part average over last 6 frequencies (gives Hartree shift U*n_sigma!)
            double sig_inf_est = 0.0;
            int n_hi = min(6, Nw_meas / 4);
            for (int n = Nw_meas - n_hi; n < Nw_meas; n++) sig_inf_est += sig_new[n].real();
            sig_inf_est /= n_hi;
            // First-moment tail c1_imag ~ Im(sig) * wn averaged over last n_hi freqs
            double c1_est = 0.0;
            for (int n = Nw_meas - n_hi; n < Nw_meas; n++) c1_est += sig_new[n].imag() * ((2 * n + 1) * PI * T);
            c1_est /= n_hi;

            for (int n = 0; n < Nw_fft; n++) {
                cd sn = (n < Nw_meas) ? sig_new[n] : cd(sig_inf_est, c1_est / ((2 * n + 1) * PI * T));
                if (n < 4) max_diff = max(max_diff, abs(sn - Sigma_K[(size_t)c * Nw_fft + n]));
                Sigma_K[(size_t)c * Nw_fft + n] = (1.0 - mix) * Sigma_K[(size_t)c * Nw_fft + n] + mix * sn;
            }
        }

        // Compute converged sector densities n_K (per spin) and -beta*G_K(beta/2)
        n_tot = 0.0;
        for (int c = 0; c < Nc; c++) {
            const auto& pe = cl.patch_eps[c];
            int np = (int)pe.size();
            double sig_inf = Sigma_K[(size_t)c * Nw_fft + (Nw_fft - 1)].real();
            double mu_eff = mu - sig_inf;
            double n_ref = 0.0;
            for (int i = 0; i < np; i++) {
                double x = beta * (pe[i] - mu_eff);
                n_ref += (x > 40.0 ? 0.0 : (x < -40.0 ? 1.0 : 1.0 / (1.0 + exp(x))));
            }
            double corr = 0.0;
            for (int n = 0; n < Nw_fft; n++) {
                double wn = (2 * n + 1) * PI * T;
                cd z = cd(mu, wn) - Sigma_K[(size_t)c * Nw_fft + n];
                cd z0 = cd(mu_eff, wn);
                double s = 0.0;
                for (int i = 0; i < np; i++) s += (1.0 / (z - pe[i]) - 1.0 / (z0 - pe[i])).real();
                corr += 2.0 * T * s;
            }
            n_K[c] = (n_ref + corr) / np;
            n_tot += 2.0 * n_K[c] / Nc;
        }
        if (iter == n_iters || iter % 3 == 0) {
            fprintf(stderr, "  iter=%2d <k>=%.1f <sgn>=%.4f n=%.5f max_dSig=%.4f\n",
                    iter, avg_k, avg_sign, n_tot, max_diff);
        }
    }

    // Compute final -beta*G_K(beta/2) for every sector and linear-extrapolated mu_eff_K = mu - ReSigma_K(0)
    vector<double> bGK(Nc, 0.0), mu_eff_K(Nc, 0.0);
    for (int c = 0; c < Nc; c++) {
        const auto& pe = cl.patch_eps[c];
        int np = (int)pe.size();
        double sig_inf = Sigma_K[(size_t)c * Nw_fft + (Nw_fft - 1)].real();
        double mu_ref = mu - sig_inf;
        double ref_sum = 0.0;
        for (int i = 0; i < np; i++) {
            double x = 0.5 * beta * (pe[i] - mu_ref);
            ref_sum += (fabs(x) < 40.0) ? (beta / (2.0 * cosh(x))) : 0.0;
        }
        double corr = 0.0;
        for (int n = 0; n < Nw_fft; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd z = cd(mu, wn) - Sigma_K[(size_t)c * Nw_fft + n];
            cd z0 = cd(mu_ref, wn);
            double s = 0.0;
            for (int i = 0; i < np; i++) s += (1.0 / (z - pe[i]) - 1.0 / (z0 - pe[i])).imag();
            double sgn_n = (n & 1) ? -1.0 : 1.0;
            corr += -2.0 * sgn_n * s;
        }
        bGK[c] = (ref_sum + corr) / np;
        // Gull 0909.1795 linear extrapolation of first 2 Matsubara frequencies:
        // ReSigma(0) = 1.5*ReSigma(w0) - 0.5*ReSigma(w1)
        double rs0 = Sigma_K[(size_t)c * Nw_fft + 0].real();
        double rs1 = Sigma_K[(size_t)c * Nw_fft + 1].real();
        mu_eff_K[c] = mu - (1.5 * rs0 - 0.5 * rs1);
    }

    int idx_C = (Nc == 8) ? 5 : ((Nc == 4) ? 1 : 0); // (pi, 0)
    int idx_B = (Nc == 8) ? 1 : 0;                    // (pi/2, pi/2) for Nc=8
    cd sC0 = Sigma_K[(size_t)idx_C * Nw_fft + 0];
    cd sC1 = Sigma_K[(size_t)idx_C * Nw_fft + 1];
    cd sB0 = Sigma_K[(size_t)idx_B * Nw_fft + 0];
    cd sB1 = Sigma_K[(size_t)idx_B * Nw_fft + 1];

    printf("DCA Nc=%d U=%.4f tp=%.4f tpp=%.4f mu=%.5f T=%.4f n=%.5f p=%.5f avg_k=%.1f avg_sgn=%.4f "
           "nC=%.5f nB=%.5f bGC=%.5f bGB=%.5f mu_effC=%.5f mu_effB=%.5f "
           "ReSigC0=%.5f ImSigC0=%.5f dImSigC=%.5f ImSigB0=%.5f dImSigB=%.5f\n",
           Nc, U, tp, tpp, mu, T, n_tot, 1.0 - n_tot, avg_k, avg_sign,
           n_K[idx_C], n_K[idx_B], bGK[idx_C], bGK[idx_B], mu_eff_K[idx_C], mu_eff_K[idx_B],
           sC0.real(), sC0.imag(), sC0.imag() - sC1.imag(), sB0.imag(), sB0.imag() - sB1.imag());

    if (!dump_prefix.empty()) {
        string fn = dump_prefix + "_dca_sig.txt";
        FILE* fp = fopen(fn.c_str(), "w");
        fprintf(fp, "# Nc=%d U=%.6f tp=%.6f tpp=%.6f mu=%.6f T=%.6f n=%.6f avg_sgn=%.5f\n",
                Nc, U, tp, tpp, mu, T, n_tot, avg_sign);
        for (int c = 0; c < Nc; c++) {
            fprintf(fp, "P %d %.6f %.6f %.6f %.6f", c, cl.K[c].first, cl.K[c].second, n_K[c], bGK[c]);
            for (int n = 0; n < Nw_meas; n++) {
                cd s = Sigma_K[(size_t)c * Nw_fft + n];
                fprintf(fp, " %.8e %.8e", s.real(), s.imag());
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    return 0;
}
