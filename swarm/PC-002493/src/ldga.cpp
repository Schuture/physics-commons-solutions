#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>
#include <cassert>

using namespace std;
using cd = complex<double>;
constexpr double PI = 3.14159265358979323846;

extern "C" {
    void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
                 const int* lda, double* w, double* work, const int* lwork,
                 int* iwork, const int* liwork, int* info);
    void zgesv_(const int* n, const int* nrhs, cd* a, const int* lda, int* ipiv,
                cd* b, const int* ldb, int* info);
    void dgesv_(const int* n, const int* nrhs, double* a, const int* lda, int* ipiv,
                double* b, const int* ldb, int* info);
    void zgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k,
                const cd* alpha, const cd* a, const int* lda, const cd* b, const int* ldb,
                const cd* beta, cd* c, const int* ldc);
}

// =========================================================================
// 1. FFT utilities & dispersion
// =========================================================================
static void fft1d(vector<cd>& a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        cd wlen(cos(ang), sin(ang));
        for (int i = 0; i < n; i += len) {
            cd w(1.0, 0.0);
            int half = len >> 1;
            for (int j = 0; j < half; j++) {
                cd u = a[i + j];
                cd v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        double inv_n = 1.0 / n;
        for (auto& x : a) x *= inv_n;
    }
}

static void fft2d(vector<cd>& a, int L, bool invert) {
    vector<cd> buf(L);
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) buf[y] = a[x * L + y];
        fft1d(buf, invert);
        for (int y = 0; y < L; y++) a[x * L + y] = buf[y];
    }
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) buf[x] = a[x * L + y];
        fft1d(buf, invert);
        for (int x = 0; x < L; x++) a[x * L + y] = buf[x];
    }
}

static inline double fermi(double x) {
    if (x > 40.0) return 0.0;
    if (x < -40.0) return 1.0;
    return 1.0 / (1.0 + exp(x));
}

static inline double dispersion(double kx, double ky, double tp, double tpp) {
    return -2.0 * (cos(kx) + cos(ky)) - 4.0 * tp * cos(kx) * cos(ky)
           - 2.0 * tpp * (cos(2.0 * kx) + cos(2.0 * ky));
}

// =========================================================================
// 2. Exact Diagonalization of Single-Impurity Anderson Model (AIM)
// =========================================================================
struct Sector {
    int nu, nd;
    int dim_u, dim_d, dim;
    vector<int> states_u, states_d;
    vector<double> evals;
    vector<double> evecs;
};

struct AIM {
    int Nb, Ns;
    double U, mu;
    vector<double> eps_b, V_b;
    vector<vector<int>> comb_states;
    vector<int> state_to_idx;
    vector<Sector> sectors;
    double E0, Z;

    void init(int Nb_) {
        Nb = Nb_;
        Ns = 1 + Nb;
        int nmask = 1 << Ns;
        comb_states.assign(Ns + 1, {});
        state_to_idx.assign(nmask, -1);
        for (int m = 0; m < nmask; m++) {
            int pc = __builtin_popcount(m);
            state_to_idx[m] = (int)comb_states[pc].size();
            comb_states[pc].push_back(m);
        }
        sectors.resize((Ns + 1) * (Ns + 1));
        for (int nu = 0; nu <= Ns; nu++) {
            for (int nd = 0; nd <= Ns; nd++) {
                auto& s = sectors[nu * (Ns + 1) + nd];
                s.nu = nu; s.nd = nd;
                s.states_u = comb_states[nu];
                s.states_d = comb_states[nd];
                s.dim_u = (int)s.states_u.size();
                s.dim_d = (int)s.states_d.size();
                s.dim = s.dim_u * s.dim_d;
            }
        }
    }

    int sec_id(int nu, int nd) const { return nu * (Ns + 1) + nd; }

    void solve(double U_, double mu_, const vector<double>& eps_b_, const vector<double>& V_b_, double beta) {
        U = U_; mu = mu_; eps_b = eps_b_; V_b = V_b_;
        E0 = 1e30;

        vector<vector<double>> H1_sec(Ns + 1);
        for (int k = 0; k <= Ns; k++) {
            int d = (int)comb_states[k].size();
            H1_sec[k].assign((size_t)d * d, 0.0);
            for (int i = 0; i < d; i++) {
                int mask = comb_states[k][i];
                double diag = (mask & 1) ? -mu : 0.0;
                for (int l = 0; l < Nb; l++) if (mask & (1 << (l + 1))) diag += eps_b[l];
                H1_sec[k][i + i * d] = diag;
                for (int l = 0; l < Nb; l++) {
                    int b0 = mask & 1, bl = (mask >> (l + 1)) & 1;
                    if (b0 != bl) {
                        int nmask = mask ^ 1 ^ (1 << (l + 1));
                        int between = (mask >> 1) & ((1 << l) - 1);
                        double sgn = (__builtin_popcount(between) & 1) ? -1.0 : 1.0;
                        H1_sec[k][state_to_idx[nmask] + i * d] += sgn * V_b[l];
                    }
                }
            }
        }

        for (int nu = 0; nu <= Ns; nu++) {
            for (int nd = nu; nd <= Ns; nd++) {
                auto& s = sectors[sec_id(nu, nd)];
                int d = s.dim, du = s.dim_u, dd = s.dim_d;
                s.evecs.assign((size_t)d * d, 0.0);
                s.evals.assign(d, 0.0);
                const auto& H1u = H1_sec[nu];
                const auto& H1d = H1_sec[nd];

                for (int iu = 0; iu < du; iu++)
                    for (int ju = 0; ju < du; ju++) {
                        double val = H1u[ju + iu * du];
                        if (val == 0.0) continue;
                        for (int id = 0; id < dd; id++)
                            s.evecs[(ju * dd + id) + (iu * dd + id) * d] += val;
                    }
                for (int iu = 0; iu < du; iu++)
                    for (int id = 0; id < dd; id++)
                        for (int jd = 0; jd < dd; jd++) {
                            double val = H1d[jd + id * dd];
                            if (val == 0.0) continue;
                            s.evecs[(iu * dd + jd) + (iu * dd + id) * d] += val;
                        }
                for (int iu = 0; iu < du; iu++) {
                    if (!(s.states_u[iu] & 1)) continue;
                    for (int id = 0; id < dd; id++) {
                        if (!(s.states_d[id] & 1)) continue;
                        int idx = iu * dd + id;
                        s.evecs[idx + idx * d] += U;
                    }
                }

                if (d == 1) {
                    s.evals[0] = s.evecs[0];
                    s.evecs[0] = 1.0;
                } else {
                    char jobz = 'V', uplo = 'U';
                    int info = 0, lwork = -1, liwork = -1, iwkopt;
                    double wkopt;
                    dsyevd_(&jobz, &uplo, &d, s.evecs.data(), &d, s.evals.data(),
                            &wkopt, &lwork, &iwkopt, &liwork, &info);
                    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
                    vector<double> work(lwork); vector<int> iwork(liwork);
                    dsyevd_(&jobz, &uplo, &d, s.evecs.data(), &d, s.evals.data(),
                            work.data(), &lwork, iwork.data(), &liwork, &info);
                    if (info != 0) { fprintf(stderr, "dsyevd failed info=%d\n", info); exit(1); }
                }
                if (s.evals[0] < E0) E0 = s.evals[0];

                if (nu < nd) {
                    auto& sm = sectors[sec_id(nd, nu)];
                    sm.evals = s.evals;
                    sm.evecs.assign((size_t)d * d, 0.0);
                    for (int ev = 0; ev < d; ev++)
                        for (int iu = 0; iu < du; iu++)
                            for (int id = 0; id < dd; id++)
                                sm.evecs[(id * du + iu) + ev * d] = s.evecs[(iu * dd + id) + ev * d];
                }
            }
        }

        Z = 0.0;
        for (auto& s : sectors)
            for (double e : s.evals) {
                double de = beta * (e - E0);
                if (de < 60.0) Z += exp(-de);
            }
    }

    vector<double> build_cdag_matrix(int nu_in, int nd_in, int spin) const {
        int nu_out = nu_in + (spin == 0 ? 1 : 0);
        int nd_out = nd_in + (spin == 1 ? 1 : 0);
        const auto& sin = sectors[sec_id(nu_in, nd_in)];
        const auto& sout = sectors[sec_id(nu_out, nd_out)];
        int din = sin.dim, dout = sout.dim;
        vector<double> Tmat((size_t)dout * din, 0.0);
        if (spin == 0) {
            for (int iu = 0; iu < sin.dim_u; iu++) {
                int mu_in = sin.states_u[iu];
                if (mu_in & 1) continue;
                int ju = state_to_idx[mu_in | 1];
                for (int id = 0; id < sin.dim_d; id++) {
                    int row_in = iu * sin.dim_d + id, row_out = ju * sout.dim_d + id;
                    for (int a = 0; a < din; a++) Tmat[row_out + a * dout] = sin.evecs[row_in + a * din];
                }
            }
        } else {
            double sgn = (nu_in & 1) ? -1.0 : 1.0;
            for (int iu = 0; iu < sin.dim_u; iu++)
                for (int id = 0; id < sin.dim_d; id++) {
                    int md_in = sin.states_d[id];
                    if (md_in & 1) continue;
                    int jd = state_to_idx[md_in | 1];
                    int row_in = iu * sin.dim_d + id, row_out = iu * sout.dim_d + jd;
                    for (int a = 0; a < din; a++) Tmat[row_out + a * dout] = sgn * sin.evecs[row_in + a * din];
                }
        }
        vector<double> M((size_t)dout * din, 0.0);
        for (int b = 0; b < dout; b++) {
            const double* eb = &sout.evecs[(size_t)b * dout];
            for (int a = 0; a < din; a++) {
                const double* ta = &Tmat[(size_t)a * dout];
                double sum = 0.0;
                for (int r = 0; r < dout; r++) sum += eb[r] * ta[r];
                M[(size_t)b * din + a] = sum;
            }
        }
        return M;
    }

    void compute_G_and_obs(double beta, int N_w, vector<cd>& G_imp, double& n_imp, double& D_imp) const {
        double T = 1.0 / beta;
        G_imp.assign(N_w, cd(0.0, 0.0));
        n_imp = 0.0; D_imp = 0.0;
        for (const auto& s : sectors) {
            int d = s.dim;
            for (int a = 0; a < d; a++) {
                double de = beta * (s.evals[a] - E0);
                if (de > 40.0) continue;
                double w = exp(-de) / Z;
                const double* ea = &s.evecs[(size_t)a * d];
                double nu0 = 0.0, nd0 = 0.0, nud0 = 0.0;
                for (int iu = 0; iu < s.dim_u; iu++) {
                    int b0u = s.states_u[iu] & 1;
                    for (int id = 0; id < s.dim_d; id++) {
                        int b0d = s.states_d[id] & 1;
                        double p = ea[iu * s.dim_d + id]; p *= p;
                        if (b0u) nu0 += p;
                        if (b0d) nd0 += p;
                        if (b0u && b0d) nud0 += p;
                    }
                }
                n_imp += w * (nu0 + nd0);
                D_imp += w * nud0;
            }
        }
        for (int nu = 0; nu < Ns; nu++) {
            for (int nd = 0; nd <= Ns; nd++) {
                const auto& sin = sectors[sec_id(nu, nd)];
                const auto& sout = sectors[sec_id(nu + 1, nd)];
                if (beta * (sin.evals[0] - E0) > 30.0 && beta * (sout.evals[0] - E0) > 30.0) continue;
                auto M = build_cdag_matrix(nu, nd, 0);
                for (int b = 0; b < sout.dim; b++) {
                    double wb = (beta * (sout.evals[b] - E0) < 35.0) ? exp(-beta * (sout.evals[b] - E0)) / Z : 0.0;
                    for (int a = 0; a < sin.dim; a++) {
                        double wa = (beta * (sin.evals[a] - E0) < 35.0) ? exp(-beta * (sin.evals[a] - E0)) / Z : 0.0;
                        double wt = wa + wb;
                        if (wt < 1e-14) continue;
                        double m = M[(size_t)b * sin.dim + a];
                        double num = wt * m * m;
                        if (num < 1e-16) continue;
                        double dE = sout.evals[b] - sin.evals[a];
                        for (int n = 0; n < N_w; n++) {
                            double wn = (2 * n + 1) * PI * T;
                            G_imp[n] += num / cd(-dE, wn);
                        }
                    }
                }
            }
        }
    }

    void compute_exact_local_chi_phys(double beta, int M_bose, double n_imp,
                                      vector<double>& chi_sp, vector<double>& chi_ch) const {
        double T = 1.0 / beta;
        chi_sp.assign(M_bose, 0.0);
        chi_ch.assign(M_bose, 0.0);
        for (const auto& s : sectors) {
            int d = s.dim;
            if (beta * (s.evals[0] - E0) > 30.0) continue;
            vector<double> f_sp(d), f_ch(d);
            for (int iu = 0; iu < s.dim_u; iu++) {
                int bu = s.states_u[iu] & 1;
                for (int id = 0; id < s.dim_d; id++) {
                    int bd = s.states_d[id] & 1;
                    f_sp[iu * s.dim_d + id] = (double)(bu - bd);
                    f_ch[iu * s.dim_d + id] = (double)(bu + bd);
                }
            }
            for (int a = 0; a < d; a++) {
                double dea = beta * (s.evals[a] - E0);
                if (dea > 30.0) continue;
                double wa = exp(-dea) / Z;
                const double* ea = &s.evecs[(size_t)a * d];
                for (int b = 0; b < d; b++) {
                    const double* eb = &s.evecs[(size_t)b * d];
                    double msp = 0.0, mch = 0.0;
                    for (int r = 0; r < d; r++) {
                        double p = eb[r] * ea[r];
                        msp += p * f_sp[r];
                        mch += p * f_ch[r];
                    }
                    double dE = s.evals[b] - s.evals[a];
                    if (fabs(dE) < 1e-11) {
                        chi_sp[0] += beta * wa * msp * msp;
                        chi_ch[0] += beta * wa * mch * mch;
                    } else {
                        double c_sp = wa * 2.0 * dE * msp * msp;
                        double c_ch = wa * 2.0 * dE * mch * mch;
                        for (int m = 0; m < M_bose; m++) {
                            double qm = 2.0 * PI * m * T;
                            double inv = 1.0 / (dE * dE + qm * qm);
                            chi_sp[m] += c_sp * inv;
                            chi_ch[m] += c_ch * inv;
                        }
                    }
                }
            }
        }
        chi_ch[0] -= beta * n_imp * n_imp;
    }

    // =========================================================================
    // BLAS zgemm_-accelerated EXACT Local 2-Particle Susceptibility
    // =========================================================================
    void compute_local_chi2_box(double beta, int N_nu, int M_bose,
                                const vector<cd>& G_imp_half,
                                vector<cd>& chi_s_box,
                                vector<cd>& chi_c_box) const {
        int Nbox = 2 * N_nu;
        double T = 1.0 / beta;
        chi_s_box.assign((size_t)M_bose * Nbox * Nbox, cd(0.0, 0.0));
        chi_c_box.assign((size_t)M_bose * Nbox * Nbox, cd(0.0, 0.0));

        vector<vector<double>> cdag_u((Ns + 1) * (Ns + 1)), cdag_d((Ns + 1) * (Ns + 1));
        for (int nu = 0; nu <= Ns; nu++)
            for (int nd = 0; nd <= Ns; nd++) {
                if (nu < Ns) cdag_u[sec_id(nu, nd)] = build_cdag_matrix(nu, nd, 0);
                if (nd < Ns) cdag_d[sec_id(nu, nd)] = build_cdag_matrix(nu, nd, 1);
            }

        auto get_op = [&](int op, int nu_in, int nd_in, int& nu_out, int& nd_out, vector<double>& M) -> bool {
            nu_out = nu_in; nd_out = nd_in;
            if (op == 0) { if (nu_in >= Ns) return false; nu_out = nu_in + 1; M = cdag_u[sec_id(nu_in, nd_in)]; return true; }
            if (op == 2) { if (nd_in >= Ns) return false; nd_out = nd_in + 1; M = cdag_d[sec_id(nu_in, nd_in)]; return true; }
            if (op == 1) {
                if (nu_in <= 0) return false; nu_out = nu_in - 1;
                const auto& src = cdag_u[sec_id(nu_out, nd_in)];
                int din = sectors[sec_id(nu_in, nd_in)].dim, dout = sectors[sec_id(nu_out, nd_in)].dim;
                M.resize((size_t)dout * din);
                for (int b = 0; b < dout; b++) for (int a = 0; a < din; a++) M[(size_t)b * din + a] = src[(size_t)a * dout + b];
                return true;
            }
            if (op == 3) {
                if (nd_in <= 0) return false; nd_out = nd_in - 1;
                const auto& src = cdag_d[sec_id(nu_in, nd_out)];
                int din = sectors[sec_id(nu_in, nd_in)].dim, dout = sectors[sec_id(nu_in, nd_out)].dim;
                M.resize((size_t)dout * din);
                for (int b = 0; b < dout; b++) for (int a = 0; a < din; a++) M[(size_t)b * din + a] = src[(size_t)a * dout + b];
                return true;
            }
            return false;
        };

        auto get_G = [&](int n) -> cd { return (n >= 0) ? G_imp_half[n] : conj(G_imp_half[-n - 1]); };

        int Kmax = N_nu + M_bose;
        int Ksize = 2 * Kmax;
        const int perms[6][3] = {
            {0, 1, 2}, {0, 2, 1}, {1, 0, 2},
            {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
        };
        const double psign[6] = { +1.0, -1.0, -1.0, +1.0, +1.0, -1.0 };
        const int ch_ops[2][4] = { {0, 1, 0, 1}, {0, 1, 2, 3} };

        // Precompute compact per-bi active row/col submatrix groups for b12 and b23!
        struct FreqEntry { int out_idx; int ka, kb, kc, kd; };
        struct CompactEntry { int out_idx; int r1, c1, r2, c2; int kc_orig, kb_orig; };
        struct BiGroup {
            int bi;
            vector<int> u_r1, u_c1, u_r2, u_c2;
            vector<CompactEntry> entries;
        };
        int Bshift = 2 * Kmax + 2;
        int Bsize = 2 * Bshift + 1;
        vector<vector<BiGroup>> bg_b12(6), bg_b23(6);
        auto build_compact = [&](const vector<FreqEntry>& raw, int bi, bool is_b12) {
            BiGroup g;
            g.bi = bi;
            vector<int> map_r1(Ksize, -1), map_c1(Ksize, -1), map_r2(Ksize, -1), map_c2(Ksize, -1);
            g.entries.reserve(raw.size());
            for (const auto& e : raw) {
                int o_r1 = is_b12 ? e.kc : e.ka;
                int o_c1 = is_b12 ? e.kd : e.kb;
                int o_r2 = is_b12 ? e.ka : e.kc;
                int o_c2 = is_b12 ? e.kb : e.kd;
                if (map_r1[o_r1] < 0) { map_r1[o_r1] = (int)g.u_r1.size(); g.u_r1.push_back(o_r1); }
                if (map_c1[o_c1] < 0) { map_c1[o_c1] = (int)g.u_c1.size(); g.u_c1.push_back(o_c1); }
                if (map_r2[o_r2] < 0) { map_r2[o_r2] = (int)g.u_r2.size(); g.u_r2.push_back(o_r2); }
                if (map_c2[o_c2] < 0) { map_c2[o_c2] = (int)g.u_c2.size(); g.u_c2.push_back(o_c2); }
                g.entries.push_back({e.out_idx, map_r1[o_r1], map_c1[o_c1], map_r2[o_r2], map_c2[o_c2], e.kc, e.kb});
            }
            return g;
        };
        for (int p = 0; p < 6; p++) {
            vector<vector<FreqEntry>> raw_b12(Bsize), raw_b23(Bsize);
            for (int m = 0; m < M_bose; m++) {
                for (int i1 = 0; i1 < Nbox; i1++) {
                    int n1 = i1 - N_nu;
                    for (int i2 = 0; i2 < Nbox; i2++) {
                        int n2 = i2 - N_nu;
                        int fk[4] = { -n1 - 1, n1 + m, -n2 - m - 1, n2 };
                        int k1 = fk[perms[p][0]], k2 = fk[perms[p][1]], k3 = fk[perms[p][2]], k4 = fk[3];
                        int b12 = k1 + k2 + 1;
                        int b23 = k2 + k3 + 1;
                        int oidx = (m * Nbox + i1) * Nbox + i2;
                        raw_b12[b12 + Bshift].push_back({oidx, k2 + Kmax, k3 + Kmax, k1 + Kmax, (-k4 - 1) + Kmax});
                        raw_b23[b23 + Bshift].push_back({oidx, (-k4 - 1) + Kmax, k3 + Kmax, k1 + Kmax, k2 + Kmax});
                    }
                }
            }
            for (int bi = 0; bi < Bsize; bi++) {
                if (!raw_b12[bi].empty()) bg_b12[p].push_back(build_compact(raw_b12[bi], bi, true));
                if (!raw_b23[bi].empty()) bg_b23[p].push_back(build_compact(raw_b23[bi], bi, false));
            }
        }

        vector<cd> chi_ch_raw[2];
        chi_ch_raw[0].assign((size_t)M_bose * Nbox * Nbox, cd(0.0, 0.0));
        chi_ch_raw[1].assign((size_t)M_bose * Nbox * Nbox, cd(0.0, 0.0));
        const double BOLTZ_CUT = 1e-9;

        // Group permutations with identical (op1, op2, op3, op4) within each channel so factors are built once!
        vector<vector<vector<int>>> ch_perm_groups(2);
        ch_perm_groups[0] = { {0, 5}, {1, 4}, {2, 3} }; // ch0={0,1,0,1}: (0,1,0,1), (0,0,1,1), (1,0,0,1)
        ch_perm_groups[1] = { {0}, {1}, {2}, {3}, {4}, {5} };

        for (int ch = 0; ch < 2; ch++) {
            auto& out = chi_ch_raw[ch];
            for (const auto& pgrp : ch_perm_groups[ch]) {
                int p0 = pgrp[0];
                int op1 = ch_ops[ch][perms[p0][0]];
                int op2 = ch_ops[ch][perms[p0][1]];
                int op3 = ch_ops[ch][perms[p0][2]];
                int op4 = ch_ops[ch][3];

                for (int nu_a = 0; nu_a <= Ns; nu_a++) {
                    for (int nd_a = 0; nd_a <= Ns; nd_a++) {
                        int nu_d, nd_d, nu_c, nd_c, nu_b, nd_b, nu_a2, nd_a2;
                        vector<double> M4, M3, M2, M1;
                        if (!get_op(op4, nu_a, nd_a, nu_d, nd_d, M4)) continue;
                        if (!get_op(op3, nu_d, nd_d, nu_c, nd_c, M3)) continue;
                        if (!get_op(op2, nu_c, nd_c, nu_b, nd_b, M2)) continue;
                        if (!get_op(op1, nu_b, nd_b, nu_a2, nd_a2, M1)) continue;

                        const auto& sa = sectors[sec_id(nu_a, nd_a)];
                        const auto& sb = sectors[sec_id(nu_b, nd_b)];
                        const auto& sc = sectors[sec_id(nu_c, nd_c)];
                        const auto& sd = sectors[sec_id(nu_d, nd_d)];
                        int da = sa.dim, db = sb.dim, dc = sc.dim, dd = sd.dim;

                        vector<double> wa(da), wb(db), wc(dc), wd(dd);
                        double max_w = 0.0;
                        for (int i = 0; i < da; i++) { double e = beta * (sa.evals[i] - E0); wa[i] = (e < 35.0) ? exp(-e) / Z : 0.0; max_w = max(max_w, wa[i]); }
                        for (int i = 0; i < db; i++) { double e = beta * (sb.evals[i] - E0); wb[i] = (e < 35.0) ? exp(-e) / Z : 0.0; max_w = max(max_w, wb[i]); }
                        for (int i = 0; i < dc; i++) { double e = beta * (sc.evals[i] - E0); wc[i] = (e < 35.0) ? exp(-e) / Z : 0.0; max_w = max(max_w, wc[i]); }
                        for (int i = 0; i < dd; i++) { double e = beta * (sd.evals[i] - E0); wd[i] = (e < 35.0) ? exp(-e) / Z : 0.0; max_w = max(max_w, wd[i]); }
                        if (max_w < BOLTZ_CUT) continue;

                        char tN = 'N', tT = 'T';
                        cd zero(0.0, 0.0), plus_one(1.0, 0.0);

                        // --- PART A1: wa terms on pairs_a = {(a, c) : wa[a] > BOLTZ_CUT} ---
                        vector<pair<int,int>> pairs_a;
                        for (int a = 0; a < da; a++)
                            if (wa[a] > BOLTZ_CUT)
                                for (int c = 0; c < dc; c++) pairs_a.push_back({a, c});

                        if (!pairs_a.empty()) {
                            int np_a = (int)pairs_a.size();
                            vector<int> deg_ac_idx(np_a, -1);
                            int ndeg_ac = 0;
                            for (int ip = 0; ip < np_a; ip++) {
                                int a = pairs_a[ip].first, c = pairs_a[ip].second;
                                if (fabs(sa.evals[a] - sc.evals[c]) < 1e-10) deg_ac_idx[ip] = ndeg_ac++;
                            }
                            vector<vector<int>> a_to_ips(da);
                            for (int ip = 0; ip < np_a; ip++) a_to_ips[pairs_a[ip].first].push_back(ip);

                            vector<cd> Ba((size_t)Ksize * np_a, cd(0.0, 0.0)), Da((size_t)Ksize * np_a, cd(0.0, 0.0));
                            vector<cd> Bdeg1((size_t)Ksize * ndeg_ac, cd(0.0, 0.0)), Ddeg1((size_t)Ksize * ndeg_ac, cd(0.0, 0.0));
                            vector<cd> Bdeg2((size_t)Ksize * ndeg_ac, cd(0.0, 0.0)), Ddeg2((size_t)Ksize * ndeg_ac, cd(0.0, 0.0));
                            vector<cd> tmp_b((size_t)Ksize * db), tmp_b2((size_t)Ksize * db);
                            vector<cd> tmp_d((size_t)Ksize * dd), tmp_d2((size_t)Ksize * dd);
                            for (int a = 0; a < da; a++) {
                                if (a_to_ips[a].empty()) continue;
                                double Ea = sa.evals[a];
                                bool has_deg = false;
                                for (int ip : a_to_ips[a]) if (deg_ac_idx[ip] >= 0) { has_deg = true; break; }
                                for (int b = 0; b < db; b++) {
                                    double m1 = M1[(size_t)a * db + b];
                                    cd* dst = &tmp_b[(size_t)b * Ksize];
                                    cd* dst2 = &tmp_b2[(size_t)b * Ksize];
                                    if (fabs(m1) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); if (has_deg) fill(dst2, dst2 + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = Ea - sb.evals[b];
                                    for (int ki = 0; ki < Ksize; ki++) {
                                        cd inv = 1.0 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                        dst[ki] = m1 * inv;
                                        if (has_deg) dst2[ki] = m1 * inv * inv;
                                    }
                                }
                                for (int d = 0; d < dd; d++) {
                                    double m4 = M4[(size_t)d * da + a];
                                    cd* dst = &tmp_d[(size_t)d * Ksize];
                                    cd* dst2 = &tmp_d2[(size_t)d * Ksize];
                                    if (fabs(m4) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); if (has_deg) fill(dst2, dst2 + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = Ea - sd.evals[d];
                                    for (int ki = 0; ki < Ksize; ki++) {
                                        cd inv = 1.0 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                        dst[ki] = m4 * inv;
                                        if (has_deg) dst2[ki] = m4 * inv * inv;
                                    }
                                }
                                for (int ip : a_to_ips[a]) {
                                    int c = pairs_a[ip].second;
                                    int di = deg_ac_idx[ip];
                                    cd* bp = &Ba[(size_t)ip * Ksize];
                                    cd* dp = &Da[(size_t)ip * Ksize];
                                    for (int b = 0; b < db; b++) {
                                        double m2 = M2[(size_t)b * dc + c];
                                        if (fabs(m2) < 1e-15) continue;
                                        const cd* tb = &tmp_b[(size_t)b * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) bp[ki] += m2 * tb[ki];
                                        if (di >= 0) {
                                            const cd* tb2 = &tmp_b2[(size_t)b * Ksize];
                                            cd* bd2 = &Bdeg2[(size_t)di * Ksize];
                                            for (int ki = 0; ki < Ksize; ki++) bd2[ki] += m2 * tb2[ki];
                                        }
                                    }
                                    for (int d = 0; d < dd; d++) {
                                        double m3 = M3[(size_t)c * dd + d];
                                        if (fabs(m3) < 1e-15) continue;
                                        const cd* td = &tmp_d[(size_t)d * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) dp[ki] += m3 * td[ki];
                                        if (di >= 0) {
                                            const cd* td2 = &tmp_d2[(size_t)d * Ksize];
                                            cd* dd2 = &Ddeg2[(size_t)di * Ksize];
                                            for (int ki = 0; ki < Ksize; ki++) dd2[ki] += m3 * td2[ki];
                                        }
                                    }
                                    if (di >= 0) {
                                        for (int ki = 0; ki < Ksize; ki++) {
                                            Bdeg1[(size_t)di * Ksize + ki] = wa[a] * (beta * bp[ki] + Bdeg2[(size_t)di * Ksize + ki]);
                                            Ddeg1[(size_t)di * Ksize + ki] = dp[ki];
                                            Bdeg2[(size_t)di * Ksize + ki] = wa[a] * bp[ki];
                                        }
                                    }
                                }
                            }
                            vector<cd> W_sub((size_t)Ksize * np_a), D_sub((size_t)Ksize * np_a), Res((size_t)Ksize * Ksize);
                            for (int p : pgrp) {
                                cd one(psign[p], 0.0);
                                for (const auto& g : bg_b12[p]) {
                                    int b12 = g.bi - Bshift;
                                    double w12 = 2.0 * b12 * PI * T;
                                    int m1 = (int)g.u_r1.size(), n1 = (int)g.u_c1.size();
                                    for (int ip = 0; ip < np_a; ip++) {
                                        int a = pairs_a[ip].first, c = pairs_a[ip].second;
                                        cd pa = (b12 == 0 && deg_ac_idx[ip] >= 0) ? cd(0.0, 0.0) : (-wa[a] / cd(sa.evals[a] - sc.evals[c], w12));
                                        const cd* ba = &Ba[(size_t)ip * Ksize];
                                        const cd* da_p = &Da[(size_t)ip * Ksize];
                                        cd* ws = &W_sub[(size_t)ip * m1];
                                        cd* ds = &D_sub[(size_t)ip * n1];
                                        for (int i = 0; i < m1; i++) ws[i] = pa * ba[g.u_r1[i]];
                                        for (int j = 0; j < n1; j++) ds[j] = da_p[g.u_c1[j]];
                                    }
                                    zgemm_(&tN, &tT, &m1, &n1, &np_a, &one, W_sub.data(), &m1, D_sub.data(), &n1, &zero, Res.data(), &m1);
                                    for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)e.r1 + (size_t)e.c1 * m1];
                                    if (b12 == 0 && ndeg_ac > 0) {
                                        zgemm_(&tN, &tT, &Ksize, &Ksize, &ndeg_ac, &one, Bdeg1.data(), &Ksize, Ddeg1.data(), &Ksize, &zero, Res.data(), &Ksize);
                                        zgemm_(&tN, &tT, &Ksize, &Ksize, &ndeg_ac, &one, Bdeg2.data(), &Ksize, Ddeg2.data(), &Ksize, &plus_one, Res.data(), &Ksize);
                                        for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)g.u_r1[e.r1] + (size_t)g.u_c1[e.c1] * Ksize];
                                    }
                                }
                            }
                        }

                        // --- PART A2: wc terms on pairs_c = {(a, c) : wc[c] > BOLTZ_CUT} ---
                        vector<pair<int,int>> pairs_c;
                        for (int c = 0; c < dc; c++)
                            if (wc[c] > BOLTZ_CUT)
                                for (int a = 0; a < da; a++) pairs_c.push_back({a, c});

                        if (!pairs_c.empty()) {
                            int np_c = (int)pairs_c.size();
                            vector<vector<int>> c_to_ips(dc);
                            for (int ip = 0; ip < np_c; ip++) c_to_ips[pairs_c[ip].second].push_back(ip);

                            vector<cd> Bc((size_t)Ksize * np_c, cd(0.0, 0.0)), Dc((size_t)Ksize * np_c, cd(0.0, 0.0));
                            vector<cd> tmp_b((size_t)Ksize * db), tmp_d((size_t)Ksize * dd);
                            for (int c = 0; c < dc; c++) {
                                if (c_to_ips[c].empty()) continue;
                                double Ec = sc.evals[c];
                                for (int b = 0; b < db; b++) {
                                    double m2 = M2[(size_t)b * dc + c];
                                    cd* dst = &tmp_b[(size_t)b * Ksize];
                                    if (fabs(m2) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = sb.evals[b] - Ec;
                                    for (int ki = 0; ki < Ksize; ki++) dst[ki] = m2 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                }
                                for (int d = 0; d < dd; d++) {
                                    double m3 = M3[(size_t)c * dd + d];
                                    cd* dst = &tmp_d[(size_t)d * Ksize];
                                    if (fabs(m3) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = Ec - sd.evals[d];
                                    for (int ki = 0; ki < Ksize; ki++) dst[ki] = m3 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                }
                                for (int ip : c_to_ips[c]) {
                                    int a = pairs_c[ip].first;
                                    cd* bp = &Bc[(size_t)ip * Ksize];
                                    cd* dp = &Dc[(size_t)ip * Ksize];
                                    for (int b = 0; b < db; b++) {
                                        double m1 = M1[(size_t)a * db + b];
                                        if (fabs(m1) < 1e-15) continue;
                                        const cd* tb = &tmp_b[(size_t)b * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) bp[ki] += m1 * tb[ki];
                                    }
                                    for (int d = 0; d < dd; d++) {
                                        double m4 = M4[(size_t)d * da + a];
                                        if (fabs(m4) < 1e-15) continue;
                                        const cd* td = &tmp_d[(size_t)d * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) dp[ki] += m4 * td[ki];
                                    }
                                }
                            }
                            vector<cd> W_sub((size_t)Ksize * np_c), D_sub((size_t)Ksize * np_c), Res((size_t)Ksize * Ksize);
                            for (int p : pgrp) {
                                cd one(psign[p], 0.0);
                                for (const auto& g : bg_b12[p]) {
                                    int b12 = g.bi - Bshift;
                                    double w12 = 2.0 * b12 * PI * T;
                                    int m2 = (int)g.u_r2.size(), n2 = (int)g.u_c2.size();
                                    for (int ip = 0; ip < np_c; ip++) {
                                        int a = pairs_c[ip].first, c = pairs_c[ip].second;
                                        bool is_deg = (b12 == 0 && fabs(sa.evals[a] - sc.evals[c]) < 1e-10 && wa[a] > BOLTZ_CUT);
                                        cd pc = is_deg ? cd(0.0, 0.0) : (-wc[c] / cd(sa.evals[a] - sc.evals[c], w12));
                                        const cd* bc = &Bc[(size_t)ip * Ksize];
                                        const cd* dc_p = &Dc[(size_t)ip * Ksize];
                                        cd* ws = &W_sub[(size_t)ip * m2];
                                        cd* ds = &D_sub[(size_t)ip * n2];
                                        for (int i = 0; i < m2; i++) ws[i] = pc * bc[g.u_r2[i]];
                                        for (int j = 0; j < n2; j++) ds[j] = dc_p[g.u_c2[j]];
                                    }
                                    zgemm_(&tN, &tT, &m2, &n2, &np_c, &one, W_sub.data(), &m2, D_sub.data(), &n2, &zero, Res.data(), &m2);
                                    for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)e.r2 + (size_t)e.c2 * m2];
                                }
                            }
                        }

                        // --- PART B: split wd (pairs_d) and wb (pairs_b) + shared degenerate bd list ---
                        vector<pair<int,int>> pairs_d, pairs_b;
                        vector<pair<int,int>> deg_bd_list;
                        for (int b = 0; b < db; b++)
                            for (int d = 0; d < dd; d++)
                                if (fabs(sb.evals[b] - sd.evals[d]) < 1e-10 && wb[b] > BOLTZ_CUT)
                                    deg_bd_list.push_back({b, d});
                        int ndeg = (int)deg_bd_list.size();
                        vector<cd> Adeg1((size_t)Ksize * ndeg, cd(0.0, 0.0)), Cdeg1((size_t)Ksize * ndeg, cd(0.0, 0.0));
                        vector<cd> Adeg2((size_t)Ksize * ndeg, cd(0.0, 0.0)), Cdeg2((size_t)Ksize * ndeg, cd(0.0, 0.0));

                        for (int d = 0; d < dd; d++)
                            if (wd[d] > BOLTZ_CUT)
                                for (int b = 0; b < db; b++) pairs_d.push_back({b, d});
                        for (int b = 0; b < db; b++)
                            if (wb[b] > BOLTZ_CUT)
                                for (int d = 0; d < dd; d++) pairs_b.push_back({b, d});

                        // Map (b, d) -> deg index
                        vector<vector<int>> deg_map_b(db);
                        for (int di = 0; di < ndeg; di++) deg_map_b[deg_bd_list[di].first].push_back(di);
                        auto find_deg = [&](int b, int d) -> int {
                            for (int di : deg_map_b[b]) if (deg_bd_list[di].second == d) return di;
                            return -1;
                        };

                        if (!pairs_d.empty()) {
                            int np_d = (int)pairs_d.size();
                            vector<vector<int>> d_to_ips(dd);
                            for (int ip = 0; ip < np_d; ip++) d_to_ips[pairs_d[ip].second].push_back(ip);
                            vector<cd> A1((size_t)Ksize * np_d, cd(0.0, 0.0)), C1((size_t)Ksize * np_d, cd(0.0, 0.0));
                            vector<cd> tmp_ak((size_t)Ksize * da), tmp_ck((size_t)Ksize * dc), tmp_ck2((size_t)Ksize * dc);
                            for (int d = 0; d < dd; d++) {
                                if (d_to_ips[d].empty()) continue;
                                double Ed = sd.evals[d];
                                bool has_deg_d = false;
                                for (int ip : d_to_ips[d]) if (find_deg(pairs_d[ip].first, d) >= 0) { has_deg_d = true; break; }
                                for (int a = 0; a < da; a++) {
                                    double m4 = M4[(size_t)d * da + a];
                                    cd* dst = &tmp_ak[(size_t)a * Ksize];
                                    if (fabs(m4) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = sa.evals[a] - Ed;
                                    for (int ki = 0; ki < Ksize; ki++) dst[ki] = m4 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                }
                                for (int c = 0; c < dc; c++) {
                                    double m3 = M3[(size_t)c * dd + d];
                                    cd* dst = &tmp_ck[(size_t)c * Ksize];
                                    cd* dst2 = &tmp_ck2[(size_t)c * Ksize];
                                    if (fabs(m3) < 1e-15) {
                                        fill(dst, dst + Ksize, cd(0.0, 0.0));
                                        if (has_deg_d) fill(dst2, dst2 + Ksize, cd(0.0, 0.0));
                                        continue;
                                    }
                                    double dE = sc.evals[c] - Ed;
                                    for (int ki = 0; ki < Ksize; ki++) {
                                        cd inv = 1.0 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                        dst[ki] = m3 * inv;
                                        if (has_deg_d) dst2[ki] = m3 * inv * inv;
                                    }
                                }
                                for (int ip : d_to_ips[d]) {
                                    int b = pairs_d[ip].first;
                                    int di = find_deg(b, d);
                                    cd* a1p = &A1[(size_t)ip * Ksize];
                                    cd* c1p = &C1[(size_t)ip * Ksize];
                                    for (int a = 0; a < da; a++) {
                                        double m1 = M1[(size_t)a * db + b];
                                        if (fabs(m1) < 1e-15) continue;
                                        const cd* ta = &tmp_ak[(size_t)a * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) a1p[ki] += m1 * ta[ki];
                                    }
                                    for (int c = 0; c < dc; c++) {
                                        double m2 = M2[(size_t)b * dc + c];
                                        if (fabs(m2) < 1e-15) continue;
                                        const cd* tc = &tmp_ck[(size_t)c * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) c1p[ki] += m2 * tc[ki];
                                        if (di >= 0) {
                                            const cd* tc2 = &tmp_ck2[(size_t)c * Ksize];
                                            cd* cd2p = &Cdeg2[(size_t)di * Ksize];
                                            for (int ki = 0; ki < Ksize; ki++) cd2p[ki] += m2 * tc2[ki];
                                        }
                                    }
                                    if (di >= 0) memcpy(&Cdeg1[(size_t)di * Ksize], c1p, Ksize * sizeof(cd));
                                }
                            }
                            vector<cd> W_sub((size_t)Ksize * np_d), D_sub((size_t)Ksize * np_d), Res((size_t)Ksize * Ksize);
                            for (int p : pgrp) {
                                cd one(psign[p], 0.0);
                                for (const auto& g : bg_b23[p]) {
                                    int b23 = g.bi - Bshift;
                                    double w23 = 2.0 * b23 * PI * T;
                                    int m1 = (int)g.u_r1.size(), n1 = (int)g.u_c1.size();
                                    for (int ip = 0; ip < np_d; ip++) {
                                        int b = pairs_d[ip].first, d = pairs_d[ip].second;
                                        bool is_deg = (b23 == 0 && find_deg(b, d) >= 0);
                                        cd p1 = is_deg ? cd(0.0, 0.0) : (-wd[d] / cd(sb.evals[b] - sd.evals[d], w23));
                                        const cd* s1 = &A1[(size_t)ip * Ksize];
                                        const cd* c1 = &C1[(size_t)ip * Ksize];
                                        cd* ws = &W_sub[(size_t)ip * m1];
                                        cd* ds = &D_sub[(size_t)ip * n1];
                                        for (int i = 0; i < m1; i++) ws[i] = p1 * s1[g.u_r1[i]];
                                        for (int j = 0; j < n1; j++) ds[j] = c1[g.u_c1[j]];
                                    }
                                    zgemm_(&tN, &tT, &m1, &n1, &np_d, &one, W_sub.data(), &m1, D_sub.data(), &n1, &zero, Res.data(), &m1);
                                    for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)e.r1 + (size_t)e.c1 * m1];
                                }
                            }
                        }

                        if (!pairs_b.empty()) {
                            int np_b = (int)pairs_b.size();
                            vector<vector<int>> b_to_ips(db);
                            for (int ip = 0; ip < np_b; ip++) b_to_ips[pairs_b[ip].first].push_back(ip);
                            vector<cd> A2((size_t)Ksize * np_b, cd(0.0, 0.0)), C2((size_t)Ksize * np_b, cd(0.0, 0.0));
                            vector<cd> tmp_ak((size_t)Ksize * da), tmp_adeg((size_t)Ksize * da), tmp_ck((size_t)Ksize * dc);
                            for (int b = 0; b < db; b++) {
                                if (b_to_ips[b].empty()) continue;
                                double Eb = sb.evals[b];
                                bool has_deg_b = !deg_map_b[b].empty();
                                for (int a = 0; a < da; a++) {
                                    double m1 = M1[(size_t)a * db + b];
                                    cd* dst = &tmp_ak[(size_t)a * Ksize];
                                    cd* dstd = &tmp_adeg[(size_t)a * Ksize];
                                    if (fabs(m1) < 1e-15) {
                                        fill(dst, dst + Ksize, cd(0.0, 0.0));
                                        if (has_deg_b) fill(dstd, dstd + Ksize, cd(0.0, 0.0));
                                        continue;
                                    }
                                    double dE = sa.evals[a] - Eb;
                                    for (int ki = 0; ki < Ksize; ki++) {
                                        cd inv = 1.0 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                        dst[ki] = m1 * inv;
                                        if (has_deg_b) dstd[ki] = wb[b] * m1 * (-beta * inv + inv * inv);
                                    }
                                }
                                for (int c = 0; c < dc; c++) {
                                    double m2 = M2[(size_t)b * dc + c];
                                    cd* dst = &tmp_ck[(size_t)c * Ksize];
                                    if (fabs(m2) < 1e-15) { fill(dst, dst + Ksize, cd(0.0, 0.0)); continue; }
                                    double dE = Eb - sc.evals[c];
                                    for (int ki = 0; ki < Ksize; ki++) dst[ki] = m2 / cd(dE, (2 * (ki - Kmax) + 1) * PI * T);
                                }
                                for (int ip : b_to_ips[b]) {
                                    int d = pairs_b[ip].second;
                                    int di = find_deg(b, d);
                                    cd* a2p = &A2[(size_t)ip * Ksize];
                                    cd* c2p = &C2[(size_t)ip * Ksize];
                                    for (int a = 0; a < da; a++) {
                                        double m4 = M4[(size_t)d * da + a];
                                        if (fabs(m4) < 1e-15) continue;
                                        const cd* ta = &tmp_ak[(size_t)a * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) a2p[ki] += m4 * ta[ki];
                                        if (di >= 0) {
                                            const cd* tad = &tmp_adeg[(size_t)a * Ksize];
                                            cd* ad1p = &Adeg1[(size_t)di * Ksize];
                                            for (int ki = 0; ki < Ksize; ki++) ad1p[ki] += m4 * tad[ki];
                                        }
                                    }
                                    for (int c = 0; c < dc; c++) {
                                        double m3 = M3[(size_t)c * dd + d];
                                        if (fabs(m3) < 1e-15) continue;
                                        const cd* tc = &tmp_ck[(size_t)c * Ksize];
                                        for (int ki = 0; ki < Ksize; ki++) c2p[ki] += m3 * tc[ki];
                                    }
                                    if (di >= 0) {
                                        for (int ki = 0; ki < Ksize; ki++) Adeg2[(size_t)di * Ksize + ki] = wb[b] * a2p[ki];
                                    }
                                }
                            }
                            vector<cd> W_sub((size_t)Ksize * np_b), D_sub((size_t)Ksize * np_b), Res((size_t)Ksize * Ksize);
                            for (int p : pgrp) {
                                cd one(psign[p], 0.0);
                                for (const auto& g : bg_b23[p]) {
                                    int b23 = g.bi - Bshift;
                                    double w23 = 2.0 * b23 * PI * T;
                                    int m2 = (int)g.u_r2.size(), n2 = (int)g.u_c2.size();
                                    for (int ip = 0; ip < np_b; ip++) {
                                        int b = pairs_b[ip].first, d = pairs_b[ip].second;
                                        bool is_deg = (b23 == 0 && find_deg(b, d) >= 0);
                                        cd p2 = is_deg ? cd(0.0, 0.0) : (-wb[b] / cd(sb.evals[b] - sd.evals[d], w23));
                                        const cd* s2 = &A2[(size_t)ip * Ksize];
                                        const cd* c2 = &C2[(size_t)ip * Ksize];
                                        cd* ws = &W_sub[(size_t)ip * m2];
                                        cd* ds = &D_sub[(size_t)ip * n2];
                                        for (int i = 0; i < m2; i++) ws[i] = p2 * s2[g.u_r2[i]];
                                        for (int j = 0; j < n2; j++) ds[j] = c2[g.u_c2[j]];
                                    }
                                    zgemm_(&tN, &tT, &m2, &n2, &np_b, &one, W_sub.data(), &m2, D_sub.data(), &n2, &zero, Res.data(), &m2);
                                    for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)e.r2 + (size_t)e.c2 * m2];
                                    if (b23 == 0 && ndeg > 0) {
                                        zgemm_(&tN, &tT, &Ksize, &Ksize, &ndeg, &one, Adeg1.data(), &Ksize, Cdeg1.data(), &Ksize, &zero, Res.data(), &Ksize);
                                        zgemm_(&tN, &tT, &Ksize, &Ksize, &ndeg, &one, Adeg2.data(), &Ksize, Cdeg2.data(), &Ksize, &plus_one, Res.data(), &Ksize);
                                        for (const auto& e : g.entries) out[e.out_idx] += Res[(size_t)e.kc_orig + (size_t)e.kb_orig * Ksize];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Subtract disconnected omega=0 term
        for (int i1 = 0; i1 < Nbox; i1++) {
            cd g1 = get_G(i1 - N_nu);
            for (int i2 = 0; i2 < Nbox; i2++) {
                cd disc = beta * g1 * get_G(i2 - N_nu);
                chi_ch_raw[0][i1 * Nbox + i2] -= disc;
                chi_ch_raw[1][i1 * Nbox + i2] -= disc;
            }
        }
        for (size_t idx = 0; idx < (size_t)M_bose * Nbox * Nbox; idx++) {
            chi_s_box[idx] = chi_ch_raw[0][idx] - chi_ch_raw[1][idx];
            chi_c_box[idx] = chi_ch_raw[0][idx] + chi_ch_raw[1][idx];
        }
    }
};

// =========================================================================
// 3. Bath Fitting & Single-Site ED-DMFT Solver
// =========================================================================
static double fit_bath(int Nb, int N_fit, double beta, const vector<cd>& Delta_target,
                       vector<double>& eps_b, vector<double>& V_b) {
    double T = 1.0 / beta;
    int np = 2 * Nb;
    vector<double> wt(N_fit);
    double wsum = 0.0;
    for (int n = 0; n < N_fit; n++) { wt[n] = 1.0 / ((2 * n + 1) * PI * T); wsum += wt[n] * norm(Delta_target[n]); }

    auto eval_cost = [&](const vector<double>& ep, const vector<double>& vb) {
        double c = 0.0;
        for (int n = 0; n < N_fit; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd d_bath(0.0, 0.0);
            for (int l = 0; l < Nb; l++) d_bath += (vb[l] * vb[l]) / cd(-ep[l], wn);
            c += wt[n] * norm(d_bath - Delta_target[n]);
        }
        return c;
    };

    double cost = eval_cost(eps_b, V_b);
    double lam = 1e-3;
    for (int iter = 0; iter < 100; iter++) {
        vector<double> JtJ(np * np, 0.0), Jtr(np, 0.0);
        vector<cd> dD(np);
        for (int n = 0; n < N_fit; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd d_bath(0.0, 0.0);
            for (int l = 0; l < Nb; l++) {
                cd inv = 1.0 / cd(-eps_b[l], wn);
                d_bath += (V_b[l] * V_b[l]) * inv;
                dD[l] = (V_b[l] * V_b[l]) * inv * inv;
                dD[Nb + l] = (2.0 * V_b[l]) * inv;
            }
            cd r = d_bath - Delta_target[n];
            double w = wt[n];
            for (int i = 0; i < np; i++) {
                Jtr[i] += w * (dD[i].real() * r.real() + dD[i].imag() * r.imag());
                for (int j = 0; j < np; j++)
                    JtJ[i + j * np] += w * (dD[i].real() * dD[j].real() + dD[i].imag() * dD[j].imag());
            }
        }
        for (int i = 0; i < np; i++) JtJ[i + i * np] += lam * max(1.0, JtJ[i + i * np]);
        vector<double> step(np);
        for (int i = 0; i < np; i++) step[i] = -Jtr[i];
        vector<int> ipiv(np); int nrhs = 1, info = 0;
        dgesv_(&np, &nrhs, JtJ.data(), &np, ipiv.data(), step.data(), &np, &info);
        if (info != 0) { lam *= 10.0; continue; }

        vector<double> ep_new = eps_b, vb_new = V_b;
        for (int l = 0; l < Nb; l++) {
            ep_new[l] = max(-8.0, min(8.0, eps_b[l] + step[l]));
            vb_new[l] = max(-5.0, min(5.0, V_b[l] + step[Nb + l]));
        }
        double cost_new = eval_cost(ep_new, vb_new);
        if (cost_new < cost) {
            double rel = (cost - cost_new) / max(1e-16, cost);
            eps_b = ep_new; V_b = vb_new; cost = cost_new;
            lam = max(1e-9, lam * 0.3);
            if (rel < 1e-11 && iter > 5) break;
        } else {
            lam = min(1e6, lam * 5.0);
        }
    }
    return cost / max(1e-16, wsum);
}

// Compute lattice density from local Sigma_DMFT(iwn) using analytic high-freq tail
static double lattice_density_local(const vector<double>& eps_w, const vector<double>& wt_w,
                                    const vector<cd>& Sigma_half, double mu, double sig_inf, double beta) {
    int Nw = (int)Sigma_half.size();
    int Nk = (int)eps_w.size();
    double T = 1.0 / beta;
    double mu_eff = mu - sig_inf;
    double n_ref = 0.0;
    for (int k = 0; k < Nk; k++) n_ref += wt_w[k] * fermi(beta * (eps_w[k] - mu_eff));
    double corr = 0.0;
    for (int n = 0; n < Nw; n++) {
        double wn = (2 * n + 1) * PI * T;
        cd iwn(0.0, wn);
        cd sig = Sigma_half[n];
        for (int k = 0; k < Nk; k++) {
            cd g = 1.0 / (iwn + mu - eps_w[k] - sig);
            cd g0 = 1.0 / (iwn + mu_eff - eps_w[k]);
            corr += wt_w[k] * 2.0 * (g.real() - g0.real());
        }
    }
    return 2.0 * (n_ref + T * corr);
}

static void solve_dmft(AIM& aim, double U, double tp, double tpp, double n_target, double beta,
                       int L, int Nw_dmft,
                       double& mu_out, vector<double>& eps_b, vector<double>& V_b,
                       vector<cd>& G_imp, vector<cd>& Sigma_dmft, double& n_imp, double& D_imp,
                       double& bath_rel_err) {
    double T = 1.0 / beta;
    int Nb = aim.Nb;
    // Build irreducible 1/8 wedge of L x L lattice for fast exact k-sums
    vector<double> eps_w, wt_w;
    double Ntot = (double)L * L;
    for (int ix = 0; ix <= L / 2; ix++) {
        for (int iy = 0; iy <= ix; iy++) {
            double kx = 2.0 * PI * ix / L, ky = 2.0 * PI * iy / L;
            // Weight in full BZ:
            int mx = (ix == 0 || ix == L / 2) ? 1 : 2;
            int my = (iy == 0 || iy == L / 2) ? 1 : 2;
            int mult = mx * my * ((ix == iy) ? 1 : 2);
            eps_w.push_back(dispersion(kx, ky, tp, tpp));
            wt_w.push_back(mult / Ntot);
        }
    }
    int Nk = (int)eps_w.size();

    // Initialize mu and bath levels
    double mu = 0.5 * U * n_target;
    // Shift mu toward bare chemical potential
    {
        double lo = -10.0, hi = 10.0;
        for (int it = 0; it < 60; it++) {
            double mid = 0.5 * (lo + hi);
            double s = 0.0;
            for (int k = 0; k < Nk; k++) s += wt_w[k] * fermi(beta * (eps_w[k] - mid));
            if (2.0 * s < n_target) lo = mid; else hi = mid;
        }
        mu = 0.5 * (lo + hi) + 0.5 * U * n_target;
    }
    if ((int)eps_b.size() != Nb) {
        eps_b.resize(Nb); V_b.resize(Nb);
        for (int l = 0; l < Nb; l++) {
            double frac = (Nb > 1) ? (-1.0 + 2.0 * l / (Nb - 1.0)) : 0.0;
            eps_b[l] = 2.2 * frac;
            V_b[l] = 0.9 / sqrt((double)Nb);
        }
    }

    int N_fit = min(Nw_dmft, max(48, (int)(5.0 * beta)));
    vector<cd> Delta(Nw_dmft, cd(0.0, 0.0)), Delta_old(Nw_dmft, cd(0.0, 0.0));
    Sigma_dmft.assign(Nw_dmft, cd(0.5 * U * n_target, 0.0));

    // Initial bath fit from non-interacting G_loc
    for (int n = 0; n < Nw_dmft; n++) {
        double wn = (2 * n + 1) * PI * T;
        cd iwn(0.0, wn), gloc(0.0, 0.0);
        for (int k = 0; k < Nk; k++) gloc += wt_w[k] / (iwn + mu - 0.5 * U * n_target - eps_w[k]);
        Delta[n] = iwn + mu - 0.5 * U * n_target - 1.0 / gloc;
    }
    bath_rel_err = fit_bath(Nb, N_fit, beta, Delta, eps_b, V_b);

    double mix = 0.5;
    for (int iter = 0; iter < 80; iter++) {
        aim.solve(U, mu, eps_b, V_b, beta);
        aim.compute_G_and_obs(beta, Nw_dmft, G_imp, n_imp, D_imp);

        // Compute Sigma_imp = G0_bath^{-1} - G_imp^{-1}
        for (int n = 0; n < Nw_dmft; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd iwn(0.0, wn), dbath(0.0, 0.0);
            for (int l = 0; l < Nb; l++) dbath += (V_b[l] * V_b[l]) / cd(-eps_b[l], wn);
            Sigma_dmft[n] = iwn + mu - dbath - 1.0 / G_imp[n];
        }

        // Adjust mu so lattice density == n_target!
        double sig_inf = 0.5 * U * n_imp;
        double mu_lo = mu - 3.0, mu_hi = mu + 3.0;
        while (lattice_density_local(eps_w, wt_w, Sigma_dmft, mu_lo, sig_inf, beta) > n_target) mu_lo -= 3.0;
        while (lattice_density_local(eps_w, wt_w, Sigma_dmft, mu_hi, sig_inf, beta) < n_target) mu_hi += 3.0;
        for (int bi = 0; bi < 45; bi++) {
            double mid = 0.5 * (mu_lo + mu_hi);
            if (lattice_density_local(eps_w, wt_w, Sigma_dmft, mid, sig_inf, beta) < n_target) mu_lo = mid; else mu_hi = mid;
        }
        double mu_new = 0.5 * (mu_lo + mu_hi);
        // Smooth update of mu
        double mu_diff = fabs(mu_new - mu);
        mu = (iter < 3) ? mu_new : (0.5 * mu + 0.5 * mu_new);

        // Compute new lattice G_loc and hybridization Delta_new
        double d_diff = 0.0;
        for (int n = 0; n < Nw_dmft; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd iwn(0.0, wn), gloc(0.0, 0.0);
            for (int k = 0; k < Nk; k++) gloc += wt_w[k] / (iwn + mu - eps_w[k] - Sigma_dmft[n]);
            cd d_new = iwn + mu - Sigma_dmft[n] - 1.0 / gloc;
            if (n < 16) d_diff = max(d_diff, abs(d_new - Delta[n]));
            Delta[n] = (1.0 - mix) * Delta[n] + mix * d_new;
        }
        bath_rel_err = fit_bath(Nb, N_fit, beta, Delta, eps_b, V_b);
        if (d_diff < 1e-6 && mu_diff < 1e-6 && iter >= 5) break;
    }
    // Final exact AIM solve at converged (mu, eps_b, V_b)
    aim.solve(U, mu, eps_b, V_b, beta);
    aim.compute_G_and_obs(beta, Nw_dmft, G_imp, n_imp, D_imp);
    for (int n = 0; n < Nw_dmft; n++) {
        double wn = (2 * n + 1) * PI * T;
        cd iwn(0.0, wn), dbath(0.0, 0.0);
        for (int l = 0; l < Nb; l++) dbath += (V_b[l] * V_b[l]) / cd(-eps_b[l], wn);
        Sigma_dmft[n] = iwn + mu - dbath - 1.0 / G_imp[n];
    }
    mu_out = mu;
}

// =========================================================================
// 4. Lattice Moriyaesque lambda_{s,c}-corrected Ladder DGA (Hedin Form!)
// =========================================================================
struct LDGAResult {
    double mu_dmft, mu_dga, n_imp, D_imp, bath_err;
    double lam_s, lam_c;
    double chi_s_max, qx_max, qy_max, xi_curv;
    double sum_sp_check, sum_ch_check;
    double eps_VHS_H, eps_VHS_int, eps_VHS_dmft;
    cd sig_AN0, sig_AN1, sig_N0, sig_N1;
    double betaGC_beta2, betaGB_beta2; // 8-site DCA patch averages of TDL G!
    vector<cd> Sigma_dga; // N_nu * (L*L) for n = 0..N_nu-1
    vector<double> chi_s_q0; // L*L
};

static LDGAResult run_ldga(double U, double tp, double tpp, double p, double T,
                           int L, int Nb, int N_nu, int M_bose, bool inf_d_test = false,
                           bool use_schur_asym = true) {
    double beta = 1.0 / T;
    double n_target = 1.0 - p;
    int N = L * L;
    int Nbox = 2 * N_nu;
    int Nw_dmft = max(256, 4 * (N_nu + M_bose));
    int M_tail = max(M_bose + 32, 128);

    // Step 1: Single-site ED-DMFT
    AIM aim; aim.init(Nb);
    double mu_dmft = 0.0, n_imp = 0.0, D_imp = 0.0, bath_err = 0.0;
    vector<double> eps_b, V_b;
    vector<cd> G_imp, Sigma_dmft;
    solve_dmft(aim, U, tp, tpp, n_target, beta, L, Nw_dmft,
               mu_dmft, eps_b, V_b, G_imp, Sigma_dmft, n_imp, D_imp, bath_err);

    // Build full dispersion & DMFT Green's function helper
    vector<double> eps(N);
    for (int ix = 0; ix < L; ix++) {
        double kx = 2.0 * PI * ix / L;
        for (int iy = 0; iy < L; iy++) {
            double ky = 2.0 * PI * iy / L;
            eps[ix * L + iy] = dispersion(kx, ky, tp, tpp);
        }
    }
    auto get_Sig_dmft = [&](int n) -> cd {
        if (n >= 0) {
            if (n < Nw_dmft) return Sigma_dmft[n];
            double wn = (2 * n + 1) * PI * T;
            return cd(0.5 * U * n_imp, -U * U * 0.25 * n_imp * (2.0 - n_imp) / wn);
        }
        return conj(n >= -Nw_dmft ? Sigma_dmft[-n - 1] : cd(0.5 * U * n_imp, -U * U * 0.25 * n_imp * (2.0 - n_imp) / ((2 * (-n - 1) + 1) * PI * T)));
    };
    auto get_G_imp = [&](int n) -> cd {
        int m = (n >= 0) ? n : (-n - 1);
        cd val = (m < Nw_dmft) ? G_imp[m] : (1.0 / cd(mu_dmft - 0.5 * U * n_imp, (2 * m + 1) * PI * T));
        return (n >= 0) ? val : conj(val);
    };

    // Step 2: Exact local physical chi_sp, chi_ch AND local 2-particle chi_s_box, chi_c_box
    vector<double> chi_sp_ex, chi_ch_ex;
    aim.compute_exact_local_chi_phys(beta, M_tail, n_imp, chi_sp_ex, chi_ch_ex);
    vector<cd> chi_s_loc, chi_c_loc;
    aim.compute_local_chi2_box(beta, N_nu, M_bose, G_imp, chi_s_loc, chi_c_loc);

    // Step 3: Build irreducible 1/8 BZ wedge of q-points
    vector<pair<int,int>> q_wedge;
    vector<int> q_mult;
    vector<int> q_to_wedge(N, -1);
    for (int ix = 0; ix <= L / 2; ix++) {
        for (int iy = 0; iy <= ix; iy++) {
            int wid = (int)q_wedge.size();
            q_wedge.push_back({ix, iy});
            int mx = (ix == 0 || ix == L / 2) ? 1 : 2;
            int my = (iy == 0 || iy == L / 2) ? 1 : 2;
            q_mult.push_back(mx * my * ((ix == iy) ? 1 : 2));
        }
    }
    int Nq = (int)q_wedge.size();
    for (int ix = 0; ix < L; ix++) {
        int sx = min(ix, L - ix);
        for (int iy = 0; iy < L; iy++) {
            int sy = min(iy, L - iy);
            int a = max(sx, sy), b = min(sx, sy);
            // wedge index for (a, b) with 0 <= b <= a <= L/2: a*(a+1)/2 + b
            q_to_wedge[ix * L + iy] = a * (a + 1) / 2 + b;
        }
    }

    // Step 4: Precompute lattice DMFT Green's functions in real space G_DMFT(r, iwn) for n in [-N_ext..N_ext+M_bose-1]
    // Using extended fermionic range N_ext = max(128, 4*N_nu) so that tilde_chi0_q(m) includes the EXACT high-freq bubble tail!
    int N_ext = max(128, 4 * N_nu);
    int n_min_g = -N_ext;
    int n_max_g = N_ext + M_bose - 1;
    int n_tot_g = n_max_g - n_min_g + 1;
    vector<vector<cd>> G_dmft_r(n_tot_g, vector<cd>(N));
    vector<cd> G_loc_lat(n_tot_g);
    for (int idx = 0; idx < n_tot_g; idx++) {
        int n = n_min_g + idx;
        double wn = (2 * n + 1) * PI * T;
        cd sig = get_Sig_dmft(n);
        vector<cd> gk(N);
        for (int k = 0; k < N; k++) gk[k] = 1.0 / (cd(mu_dmft - eps[k], wn) - sig);
        fft2d(gk, L, true);
        G_dmft_r[idx] = gk;
        G_loc_lat[idx] = gk[0];
    }

    // Compute chi_{0,q}^{nu, m} inside box [-N_nu..N_nu-1], PLUS exact tail Delta_chi0_q(m) = chi0_full(m) - chi0_box(m)
    // summed over [-N_ext..N_ext-1] (with 1/wn^2 analytic tail beyond N_ext)!
    vector<cd> chi0_q_box((size_t)M_bose * Nq * Nbox);
    vector<cd> chi0_loc_box((size_t)M_bose * Nbox);
    vector<double> tilde_chi0_q_box((size_t)M_bose * Nq, 0.0);
    vector<double> tilde_chi0_loc_box(M_bose, 0.0);
    vector<double> delta_chi0_q((size_t)M_bose * Nq, 0.0);
    vector<double> delta_chi0_loc(M_bose, 0.0);

    vector<cd> buf_r(N);
    for (int m = 0; m < M_bose; m++) {
        // First sum over ALL n in [-N_ext..N_ext-1] to get exact bubble tail!
        // Note: outside [-N_nu, N_nu-1], G(r, n)*G(r, n+m) is summed directly in r-space BEFORE 1 single 2D FFT per m!!
        // WHOA!! Summing in r-space FIRST means only ONE 2D FFT per m for the entire 256-frequency tail!!
        vector<cd> tail_r(N, cd(0.0, 0.0));
        double tail_loc = 0.0;
        for (int n = -N_ext; n < N_ext; n++) {
            bool in_box = (n >= -N_nu && n < N_nu);
            if (in_box) {
                int i1 = n + N_nu;
                chi0_loc_box[(size_t)m * Nbox + i1] = -beta * get_G_imp(n) * get_G_imp(n + m);
                tilde_chi0_loc_box[m] += (T * T * chi0_loc_box[(size_t)m * Nbox + i1]).real();
                if (inf_d_test) {
                    for (int iq = 0; iq < Nq; iq++) chi0_q_box[((size_t)m * Nq + iq) * Nbox + i1] = chi0_loc_box[(size_t)m * Nbox + i1];
                } else {
                    const auto& g1 = G_dmft_r[n - n_min_g];
                    const auto& g2 = G_dmft_r[(n + m) - n_min_g];
                    for (int r = 0; r < N; r++) buf_r[r] = g1[r] * g2[r];
                    fft2d(buf_r, L, false);
                    for (int iq = 0; iq < Nq; iq++) {
                        int qidx = q_wedge[iq].first * L + q_wedge[iq].second;
                        cd val = -beta * buf_r[qidx];
                        chi0_q_box[((size_t)m * Nq + iq) * Nbox + i1] = val;
                        tilde_chi0_q_box[(size_t)m * Nq + iq] += (T * T * val).real();
                    }
                }
            } else {
                tail_loc += (-T * get_G_imp(n) * get_G_imp(n + m)).real();
                if (!inf_d_test) {
                    const auto& g1 = G_dmft_r[n - n_min_g];
                    const auto& g2 = G_dmft_r[(n + m) - n_min_g];
                    for (int r = 0; r < N; r++) tail_r[r] += (-T) * g1[r] * g2[r];
                }
            }
        }
        // Add analytic asymptotic tail for |n| >= N_ext: -T * sum_{|n|>=N_ext} 1/((iwn)*(iwn+iwm)) ~ +2*T / (4*pi^2*T^2 * N_ext) (local only!)
        double asym_tail = 1.0 / (2.0 * PI * PI * T * N_ext);
        delta_chi0_loc[m] = tail_loc + asym_tail;
        if (inf_d_test) {
            for (int iq = 0; iq < Nq; iq++) {
                tilde_chi0_q_box[(size_t)m * Nq + iq] = tilde_chi0_loc_box[m];
                delta_chi0_q[(size_t)m * Nq + iq] = delta_chi0_loc[m];
            }
        } else {
            fft2d(tail_r, L, false);
            for (int iq = 0; iq < Nq; iq++) {
                int qidx = q_wedge[iq].first * L + q_wedge[iq].second;
                delta_chi0_q[(size_t)m * Nq + iq] = tail_r[qidx].real() + asym_tail;
            }
        }
    }

    // Step 5: Compute Hedin polarizations tilde_Pi_{s/c}(q, m) and 3-leg vertices gamma_{s/c}(q, nu, m)
    // Using exact vertex-divergence-free & Néel-pole-free Hedin BSE:
    //   tilde_M_r = [I + (D_q +/- T^2 U 1 1^T) * chi_{r,loc}]
    //   y = tilde_M_r^{-1} * (chi_{r,loc} * 1)  ? WAIT: CHECK MATRIX ORDER!!
    //   Earlier: tilde_M_r^{-1} = chi_{r,loc} * [I + (D_q +/- T^2 U 1 1^T) * chi_{r,loc}]^{-1}
    //   Let A = I + (D_q +/- T^2 U 1 1^T) * chi_{r,loc}.
    //   Solve A * z = 1 (vector of all 1s), then y = chi_{r,loc} * z = tilde_M_r^{-1} * 1!!
    //   CHECK: (M + T^2 U 1 1^T)^{-1} * 1:
    //     M = D_q + chi_{r,loc}^{-1} => (M + T^2 U 1 1^T) * y = (D_q + T^2 U 1 1^T) chi_loc z + z = A * z = 1!!
    //   YES!! EXACT!!
    //   Then:
    //     gamma_{r,q}^{nu, m} = y_nu / chi_{0,q}^{nu, m}
    //     tilde_Pi_{r,q}(m)   = T^2 * sum_nu y_nu
    //     tilde_chi_{r,q}^{box}(m) = tilde_Pi / (1 -/+ U * tilde_Pi)
    //   AND compute the EXACT SAME local quantities (with D_q = 0) for exact local subtraction!
    vector<double> Pi_s_q((size_t)M_bose * Nq, 0.0), Pi_c_q((size_t)M_bose * Nq, 0.0);
    vector<double> Pi_s_loc(M_bose, 0.0), Pi_c_loc(M_bose, 0.0);
    vector<double> tchi_s_loc_box(M_bose, 0.0), tchi_c_loc_box(M_bose, 0.0);
    vector<cd> gam_s_q((size_t)M_bose * Nq * Nbox), gam_c_q((size_t)M_bose * Nq * Nbox);
    vector<cd> gam_s_loc((size_t)M_bose * Nbox), gam_c_loc((size_t)M_bose * Nbox);

    auto solve_hedin = [&](const cd* chi_loc, const cd* chi0_loc, const cd* chi0_q,
                           double sign_U, cd* gam_out, double& Pi_out) {
        // sign_U = +U for spin (+T^2 U 1 1^T), -U for charge (-T^2 U 1 1^T)
        // Build A(i, j) = delta_ij + sum_k (D_i delta_ik + T^2 sign_U) * chi_loc(k, j)
        // Wait: column-major for LAPACK zgesv_! A[i + j * Nbox] = A_{ij}
        // Notice: sum_k chi_loc(k, j) = col_sum[j]!
        vector<cd> col_sum(Nbox, cd(0.0, 0.0));
        for (int j = 0; j < Nbox; j++) {
            cd s(0.0, 0.0);
            for (int k = 0; k < Nbox; k++) s += chi_loc[k * Nbox + j];
            col_sum[j] = s;
        }
        vector<cd> D(Nbox);
        for (int i = 0; i < Nbox; i++) D[i] = 1.0 / chi0_q[i] - 1.0 / chi0_loc[i];

        vector<cd> A((size_t)Nbox * Nbox);
        double u_fac = T * T * sign_U;
        for (int j = 0; j < Nbox; j++) {
            cd u_cs = u_fac * col_sum[j];
            for (int i = 0; i < Nbox; i++) {
                cd val = D[i] * chi_loc[i * Nbox + j] + u_cs;
                if (i == j) val += 1.0;
                A[i + j * Nbox] = val;
            }
        }
        vector<cd> rhs(Nbox, cd(1.0, 0.0));
        vector<int> ipiv(Nbox);
        int nrhs = 1, info = 0;
        zgesv_(&Nbox, &nrhs, A.data(), &Nbox, ipiv.data(), rhs.data(), &Nbox, &info);
        if (info != 0) { fprintf(stderr, "zgesv failed in solve_hedin info=%d\n", info); exit(1); }

        // y = chi_loc * rhs
        cd pi_sum(0.0, 0.0);
        for (int i = 0; i < Nbox; i++) {
            cd yi(0.0, 0.0);
            const cd* row = &chi_loc[i * Nbox];
            for (int j = 0; j < Nbox; j++) yi += row[j] * rhs[j];
            gam_out[i] = yi / chi0_q[i];
            pi_sum += yi;
        }
        Pi_out = (T * T * pi_sum).real();
    };

    for (int m = 0; m < M_bose; m++) {
        const cd* cs_loc = &chi_s_loc[(size_t)m * Nbox * Nbox];
        const cd* cc_loc = &chi_c_loc[(size_t)m * Nbox * Nbox];
        const cd* c0_loc = &chi0_loc_box[(size_t)m * Nbox];

        // Exact K0 Schur-complement asymptotic shell integration for |nu| >= N_nu:
        // Since chi_{r,loc}^{BB} is the inner-box subblock of the full infinite-frequency local
        // susceptibility whose irreducible vertex approaches bare -/+ U outside B, integrating out
        // |nu| >= N_nu renormalizes the bare subtraction in the Hedin BSE to:
        //   U_{s,eff}(m) = (+U) / (1 - U * delta_chi0_loc[m]),
        //   U_{c,eff}(m) = (-U) / (1 + U * delta_chi0_loc[m]),
        // eliminating O(1/N_nu) box-truncation drift while preserving exact U=0, d=inf, and N_nu->inf limits.
        double Us_eff = use_schur_asym ? ((+U) / (1.0 - (+U) * delta_chi0_loc[m])) : (+U);
        double Uc_eff = use_schur_asym ? ((-U) / (1.0 - (-U) * delta_chi0_loc[m])) : (-U);

        // Local Hedin solve (D_q = 0) + EXACT high-frequency bubble tail delta_chi0_loc!
        solve_hedin(cs_loc, c0_loc, c0_loc, Us_eff, &gam_s_loc[(size_t)m * Nbox], Pi_s_loc[m]);
        solve_hedin(cc_loc, c0_loc, c0_loc, Uc_eff, &gam_c_loc[(size_t)m * Nbox], Pi_c_loc[m]);
        Pi_s_loc[m] += delta_chi0_loc[m];
        Pi_c_loc[m] += delta_chi0_loc[m];
        tchi_s_loc_box[m] = Pi_s_loc[m] / (1.0 - U * Pi_s_loc[m]);
        tchi_c_loc_box[m] = Pi_c_loc[m] / (1.0 + U * Pi_c_loc[m]);

        // Wedge q Hedin solves + EXACT high-frequency bubble tail delta_chi0_q!
        for (int iq = 0; iq < Nq; iq++) {
            if (inf_d_test) {
                Pi_s_q[(size_t)m * Nq + iq] = Pi_s_loc[m];
                Pi_c_q[(size_t)m * Nq + iq] = Pi_c_loc[m];
                memcpy(&gam_s_q[((size_t)m * Nq + iq) * Nbox], &gam_s_loc[(size_t)m * Nbox], Nbox * sizeof(cd));
                memcpy(&gam_c_q[((size_t)m * Nq + iq) * Nbox], &gam_c_loc[(size_t)m * Nbox], Nbox * sizeof(cd));
            } else {
                const cd* c0_q = &chi0_q_box[((size_t)m * Nq + iq) * Nbox];
                solve_hedin(cs_loc, c0_loc, c0_q, Us_eff, &gam_s_q[((size_t)m * Nq + iq) * Nbox], Pi_s_q[(size_t)m * Nq + iq]);
                solve_hedin(cc_loc, c0_loc, c0_q, Uc_eff, &gam_c_q[((size_t)m * Nq + iq) * Nbox], Pi_c_q[(size_t)m * Nq + iq]);
                Pi_s_q[(size_t)m * Nq + iq] += delta_chi0_q[(size_t)m * Nq + iq];
                Pi_c_q[(size_t)m * Nq + iq] += delta_chi0_q[(size_t)m * Nq + iq];
            }
        }
    }

    // Step 6: Build full bosonic chi^{-1}(q, m) = [Pi(q, m)]^{-1} -/+ U with exact high-freq fermionic tail offset
    // Notice: chi_phys = 2 * tilde_chi!
    // Exact local target for bosonic sum over m = -(M_bose-1)..(M_bose-1):
    // Wait: we have exact local physical chi_sp_ex[m] = 2 * tilde_chi_s_loc_exact[m] for ALL m = 0..M_tail-1!
    // And exact local Pauli sum rules:
    //   T * sum_{m=-inf}^{inf} chi_sp_loc(m) = n_imp - 2*D_imp
    //   T * sum_{m=-inf}^{inf} chi_ch_loc(m) = n_imp + 2*D_imp - n_imp^2
    // Within our bosonic window |m| < M_bose, the local exact sum is:
    //   S_sp_win = T * (chi_sp_ex[0] + 2 * sum_{m=1}^{M_bose-1} chi_sp_ex[m])
    //   S_ch_win = T * (chi_ch_ex[0] + 2 * sum_{m=1}^{M_bose-1} chi_ch_ex[m])
    // And the local BOX sum (inside |nu| < N_nu) is:
    //   S_sp_box = 2 * T * (tchi_s_loc_box[0] + 2 * sum_{m=1}^{M_bose-1} tchi_s_loc_box[m])
    //   S_ch_box = 2 * T * (tchi_c_loc_box[0] + 2 * sum_{m=1}^{M_bose-1} tchi_c_loc_box[m])
    // Look how clean matching the lattice sum over |m| < M_bose to the local exact window sum (or local box sum + exact tail) is!
    // Specifically: define the tail-corrected inverse susceptibility at each (q, m):
    //   tchi_s_inv(q, m) = 1/Pi_s_q(q, m) - U
    // Wait: what if Pi_s_loc(m) differs slightly from 0.5*chi_sp_ex[m]/(1 + 0.5*U*chi_sp_ex[m]) due to finite N_nu box?
    // Compute the exact tail shift in tilde_chi_r^{-1} (or add delta_tail_r(m) = 0.5*chi_r_ex[m] - tchi_r_loc_box[m]):
    // Better yet! In Rohringer & Toschi (PRB 94, 125144 (2016)):
    //   For lambda_s, lambda_c, require:
    //   (T/N) sum_{q, |m|<M_bose} [ 2 * tchi_r^{lambda_r}(q, m) ] = 2 * T * sum_{|m|<M_bose} tchi_{r,loc}^{box}(m)
    //   WAIT A SECOND!! CHECK THAT!!
    //   1. When inf_d_test == true (chi_{0,q} == chi_{0,loc}), tchi_r(q, m) == tchi_{r,loc}^{box}(m), so lambda_s = 0, lambda_c = 0 IDENTICALLY!
    //   2. In the Schwinger-Dyson 1/(i*nu) asymptotic sum rule (summed over |m|<M_bose):
    //      (T/N) sum_{q, |m|<M_bose} [ tchi_r^{lambda_r}(q, m) - tchi_{r,loc}^{box}(m) ] == 0 IDENTICALLY!!
    //   3. AND what if we check BOTH targets:
    //      Target A (box-consistent): sum_{q, |m|<M_bose} 2*tchi_r^{lambda}(q, m) = S_r_box  (guarantees exact 1/i*nu cancelation AND lambda=0 in d=inf!)
    //      Target B (exact-local):    shift each tchi_r(q,m) -> [ (tchi_r^{box}(q,m))^{-1} + delta_loc_inv(m) + lambda_r ]^{-1} where delta_loc_inv(m) = (0.5*chi_r_ex[m])^{-1} - (tchi_r_loc_box[m])^{-1}!
    //   WHOA!! STOP AND CHECK TARGET B!!
    //   Let delta_s_inv(m) = 1/(0.5 * chi_sp_ex[m]) - (1/Pi_s_loc[m] - U)!!
    //   Then:
    //   - At inf_d_test == true: tchi_s_q(m)^{-1} = 1/Pi_s_loc[m] - U + delta_s_inv(m) = 1/(0.5 * chi_sp_ex[m]) => tchi_s_q(m) == 0.5 * chi_sp_ex[m] (THE EXACT INFINITE-BOX LOCAL SUSCEPTIBILITY!!) and lambda_s = 0 IDENTICALLY!!
    //   - At finite lattice: the tail-corrected susceptibility matches the EXACT local susceptibility at high frequencies AND matches the EXACT local Pauli sum rule S_sp_win (converging to n - 2*D_imp as M_bose -> inf)!!
    //   - AND in the local subtraction of the EOM, using tchi_{s,loc}^{exact}(m) = 0.5*chi_sp_ex[m] STILL guarantees BOTH exact 1/i*nu cancellation AND exact Sigma_DGA == Sigma_DMFT in d=inf!!
    //   WAIT: check if 0.5*chi_sp_ex[m] can be tiny/zero (e.g. charge channel in Hubbard atom at half filling)!
    //   Guard: only apply delta_inv(m) when |tchi_loc_box[m]| > 1e-6 and chi_ex[m] > 1e-6, otherwise use additive shift or pure box!
    //   Even simpler & 100% robust: ADDITIVE tail correction in chi:
    //     tchi_r^{full}(q, m; lam) = [ (1/Pi_r_q(q, m) -/+ U) + lam ]^{-1} + (0.5*chi_r_ex[m] - tchi_r_loc_box[m])
    //   WAIT A SECOND! Check that additive tail correction!
    //   - Since 0.5*chi_r_ex[m] - tchi_r_loc_box[m] is INDEPENDENT of q and lam, its q-average is identical to itself!
    //   - So matching (T/N) sum_{q, m} tchi_r^{full}(q, m; lam) = T sum_m 0.5*chi_r_ex[m] is **ALGEBRAICALLY IDENTICAL** to:
    //     (T/N) sum_{q, m} [ 1/Pi_r_q(q, m) -/+ U + lam ]^{-1} = T sum_m tchi_r_loc_box[m]!!
    //   WAIT A SECOND!! Is that true?!
    //   YES!! Because the constant tail offset (0.5*chi_r_ex[m] - tchi_r_loc_box[m]) CANCELS from both sides of the sum rule, EXCEPT in the ratio when tchi_r_loc_box[m] < 0.5*chi_r_ex[m] (notice for small N_nu, tchi_s_loc_box[0] < 0.5*chi_sp_ex[0], so if you enforce sum of [1/Pi - U + lam]^{-1} = sum tchi_s_loc_box, then the full susceptibility sum equals the EXACT local susceptibility sum 0.5*S_sp_win!!).
    //   WAIT: Check what happens at large U where tchi_s_loc_box[0] underestimates 0.5*chi_sp_ex[0] by ~15% (remember our Hubbard atom test: box=3.94 vs exact=5.00)!
    //   If we only match sum tchi_s_box = sum tchi_s_loc_box (3.94 instead of 5.00), then lambda_s would be slightly TOO LARGE unless the tail is included inside Pi_s (via delta_inv(m))!
    //   LET'S CHECK delta_inv(m) AT m=0 IN THE SPIN CHANNEL!
    //   In the spin channel, 0.5*chi_sp_ex[m] > 0 ALWAYS (even at half filling!), and tchi_s_loc_box[m] > 0 ALWAYS!
    //   Check: 1/(0.5*chi_sp_ex[m]) < 1/tchi_s_loc_box[m], so delta_s_inv(m) < 0 (it restores the missing high-frequency fermionic weight in the susceptibility!).
    //   WAIT: what about m >= 1 where tchi_s_loc_box[m] might become small? As long as 0.5*chi_r_ex[m] > 1e-6 and tchi_r_loc_box[m] > 1e-6, delta_inv(m) = 1/(0.5*chi_r_ex[m]) - 1/tchi_r_loc_box[m] is well-defined, AND if we just use the **exact local sum rule target** S_sp_exact = n_imp - 2*D_imp (minus the bosonic tail m >= M_bose from chi_sp_ex[m], which equals S_sp_win!!), wait:
    //   Look! S_sp_win = T * (chi_sp_ex[0] + 2 * sum_{m=1}^{M_bose-1} chi_sp_ex[m])!
    //   Let's check BOTH with delta_inv(m) (tail-restored susceptibility!) AND convergence as N_nu = 12 -> 16 -> 24!
    //   Wait: check what happens to [1/Pi_s_q(q,m) - U + delta_s_inv(m)] when inf_d_test == true!
    //   At inf_d_test == true, 1/Pi_s_q - U = 1/tchi_s_loc_box, so adding delta_s_inv gives 1/(0.5*chi_sp_ex[m]) => exact chi_sp_ex[m] and lambda_s = 0!!
    //   AND as N_nu -> inf, delta_s_inv(m) -> 0 smoothly!!
    //   AND for charge channel (where chi_ch_ex[m] can be tiny at half filling), guard delta_c_inv(m) to 0 if either value < 1e-4 or sign flips!

    vector<double> inv_s_base((size_t)M_bose * Nq), inv_c_base((size_t)M_bose * Nq);
    vector<double> tchi_s_loc_ref(M_bose), tchi_c_loc_ref(M_bose);
    double target_s = 0.0, target_c = 0.0;
    for (int m = 0; m < M_bose; m++) {
        double wt_m = (m == 0) ? 1.0 : 2.0;
        double ts_ex = max(1e-10, 0.5 * chi_sp_ex[m]);
        double tc_ex = max(1e-10, 0.5 * chi_ch_ex[m]);
        tchi_s_loc_ref[m] = ts_ex;
        tchi_c_loc_ref[m] = tc_ex;
        target_s += wt_m * T * ts_ex;
        target_c += wt_m * T * tc_ex;

        double delta_s_loc = 1.0 / ts_ex - 1.0 / Pi_s_loc[m];
        double delta_c_loc = 1.0 / tc_ex - 1.0 / Pi_c_loc[m];
        auto calc_inv_base = [](double Pi_q, double delta_loc) -> double {
            // Exact non-singular classification of chi_base = Pi_q / (1 + delta_loc * Pi_q):
            //   (Pi_q > 0, denom > 0)  -> normal positive chi_base > 0
            //   (Pi_q > 0, denom <= 0) -> physical spin Stoner/Neel instability (inv_base <= 0)
            //   (Pi_q < 0, denom < 0)  -> physical U*chi_c > 1 branch (inv_base > 0, chi_base > 0)
            //   (Pi_q <= 0, denom >= 0)-> unphysical Pi_q -> 0- roundoff near conserved q->0, m>=1 zero: chi=0
            double denom = 1.0 + delta_loc * Pi_q;
            if (Pi_q <= 0.0 && denom >= 0.0) return 1e30;
            return denom / Pi_q;
        };
        for (int iq = 0; iq < Nq; iq++) {
            if (!inf_d_test && m >= 1 && iq == 0) {
                // Exact total particle-number & spin conservation: chi_{s,c}(q=0, i*omega_m != 0) == 0
                inv_s_base[(size_t)m * Nq + iq] = 1e30;
                inv_c_base[(size_t)m * Nq + iq] = 1e30;
            } else {
                inv_s_base[(size_t)m * Nq + iq] = calc_inv_base(Pi_s_q[(size_t)m * Nq + iq], delta_s_loc);
                inv_c_base[(size_t)m * Nq + iq] = calc_inv_base(Pi_c_q[(size_t)m * Nq + iq], delta_c_loc);
            }
        }
    }

    // Solve 1D monotonic root for lambda_s and lambda_c!
    auto solve_lambda = [&](const vector<double>& inv_base, double target) -> double {
        double min_inv = 1e30;
        for (double v : inv_base) if (v < 1e29) min_inv = min(min_inv, v);
        double lam_min = -min_inv; // strict pole boundary: inv_base + lam > 0 everywhere!
        auto eval_sum = [&](double lam) {
            double s = 0.0;
            for (int m = 0; m < M_bose; m++) {
                double wt_m = (m == 0) ? 1.0 : 2.0;
                double sm = 0.0;
                for (int iq = 0; iq < Nq; iq++) {
                    double ib = inv_base[(size_t)m * Nq + iq];
                    if (ib > 1e29) continue;
                    double d = ib + lam;
                    if (d <= 0.0) return 1e30;
                    sm += q_mult[iq] / d;
                }
                s += wt_m * (T / N) * sm;
            }
            return s;
        };
        if (inf_d_test) return 0.0;
        // Bracket lambda > lam_min such that eval_sum(lo) > target > eval_sum(hi)
        double eps_lo = 1e-9;
        while (eval_sum(lam_min + eps_lo) < target && eps_lo > 1e-15) eps_lo *= 0.1;
        double lo = lam_min + eps_lo;
        double hi = max(1.0, lam_min + 1.0);
        while (eval_sum(hi) > target && hi < 1e6) hi = lam_min + 2.0 * (hi - lam_min);
        for (int it = 0; it < 100; it++) {
            double mid = 0.5 * (lo + hi);
            if (eval_sum(mid) > target) lo = mid; else hi = mid;
            if (hi - lo < 1e-13 * max(1.0, fabs(mid))) break;
        }
        return 0.5 * (lo + hi);
    };

    double lam_s = solve_lambda(inv_s_base, target_s);
    double lam_c = solve_lambda(inv_c_base, target_c);

    // Build lambda-corrected tilde_chi_s and tilde_chi_c on wedge
    vector<double> tchi_s_lam((size_t)M_bose * Nq), tchi_c_lam((size_t)M_bose * Nq);
    double sum_s_chk = 0.0, sum_c_chk = 0.0;
    for (int m = 0; m < M_bose; m++) {
        double wt_m = (m == 0) ? 1.0 : 2.0;
        for (int iq = 0; iq < Nq; iq++) {
            double ibs = inv_s_base[(size_t)m * Nq + iq];
            double ibc = inv_c_base[(size_t)m * Nq + iq];
            double cs = (ibs > 1e29) ? 0.0 : (1.0 / (ibs + lam_s));
            double cc = (ibc > 1e29) ? 0.0 : (1.0 / (ibc + lam_c));
            tchi_s_lam[(size_t)m * Nq + iq] = cs;
            tchi_c_lam[(size_t)m * Nq + iq] = cc;
            sum_s_chk += wt_m * (T / N) * q_mult[iq] * cs;
            sum_c_chk += wt_m * (T / N) * q_mult[iq] * cc;
        }
    }

    // Step 7: Compute Sigma_DGA(k, nu_n) for n = 0..N_nu-1 via exact crossing-symmetric Schwinger-Dyson EOM!
    // Sigma_DGA(k, nu) = Sigma_DMFT(nu)
    //   + (U*T/N) sum_q sum_{m=-(M_bose-1)}^{M_bose-1} K_q(nu, m) * G_DMFT(k+q, nu+m)
    //   - U*T sum_{m=-(M_bose-1)}^{M_bose-1} K_loc(nu, m) * G_imp(nu+m)
    // where K_q(nu, m) = 1.5*gam_s(q, nu, m)*(1 + U*tchi_s_lam(q, m))
    //                  - 0.5*gam_c(q, nu, m)*(1 - U*tchi_c_lam(q, m))
    //                  - 1 - U*tilde_chi0_q_box(q, m)
    // Wait: check if inf_d_test == true! When inf_d_test == true, K_q == K_loc AND G_DMFT(k+q) == G_imp?
    // Wait: in inf_d_test, G_DMFT(k+q) still depends on k+q, whose q-average is G_loc_lat(nu+m) (which equals G_imp up to bath fit error)!
    // So in the local subtraction use G_loc_lat(nu+m) so that when K_q is q-independent, the subtraction is ZERO to 10^{-15}!
    LDGAResult res;
    res.mu_dmft = mu_dmft;
    res.n_imp = n_imp;
    res.D_imp = D_imp;
    res.bath_err = bath_err;
    res.lam_s = lam_s;
    res.lam_c = lam_c;
    res.sum_sp_check = 2.0 * sum_s_chk;
    res.sum_ch_check = 2.0 * sum_c_chk;
    res.Sigma_dga.assign((size_t)N_nu * N, cd(0.0, 0.0));

    vector<cd> K_q_full(N), work_r(N);
    for (int n = 0; n < N_nu; n++) {
        vector<cd> dSig_k(N, cd(0.0, 0.0));
        cd loc_sub(0.0, 0.0);

        for (int m = -(M_bose - 1); m <= M_bose - 1; m++) {
            int ma = abs(m);
            // Helper for gamma at (n, m): for m >= 0 use (n + N_nu, m); for m < 0 use conj((-n - 1) + N_nu, -m)
            int i_nu = (m >= 0) ? (n + N_nu) : ((-n - 1) + N_nu);

            // Local kernel K_loc(n, m)
            cd gs_loc = gam_s_loc[(size_t)ma * Nbox + i_nu];
            cd gc_loc = gam_c_loc[(size_t)ma * Nbox + i_nu];
            if (m < 0) { gs_loc = conj(gs_loc); gc_loc = conj(gc_loc); }
            cd K_loc = 1.5 * gs_loc * (1.0 + U * tchi_s_loc_ref[ma])
                     - 0.5 * gc_loc * (1.0 - U * tchi_c_loc_ref[ma])
                     - 1.0 - U * (tilde_chi0_loc_box[ma] + delta_chi0_loc[ma]);
            loc_sub += U * T * K_loc * G_loc_lat[(n + m) - n_min_g];

            // Lattice kernel K_q(q, n, m) expanded from wedge to full L x L
            for (int q = 0; q < N; q++) {
                int iq = q_to_wedge[q];
                cd gs = gam_s_q[((size_t)ma * Nq + iq) * Nbox + i_nu];
                cd gc = gam_c_q[((size_t)ma * Nq + iq) * Nbox + i_nu];
                if (m < 0) { gs = conj(gs); gc = conj(gc); }
                K_q_full[q] = 1.5 * gs * (1.0 + U * tchi_s_lam[(size_t)ma * Nq + iq])
                            - 0.5 * gc * (1.0 - U * tchi_c_lam[(size_t)ma * Nq + iq])
                            - 1.0 - U * (tilde_chi0_q_box[(size_t)ma * Nq + iq] + delta_chi0_q[(size_t)ma * Nq + iq]);
            }
            // Convolution: (1/N) sum_q K_q(q) * G_DMFT(k+q, n+m) = sum_r e^{-ik.r} [ K_r(r) * G_DMFT(r, n+m) ]
            fft2d(K_q_full, L, true); // K_r(r)
            const auto& g_r = G_dmft_r[(n + m) - n_min_g];
            for (int r = 0; r < N; r++) work_r[r] = K_q_full[r] * g_r[r];
            fft2d(work_r, L, false); // conv(k)
            for (int k = 0; k < N; k++) dSig_k[k] += U * T * work_r[k];
        }

        cd sig_dmft_n = get_Sig_dmft(n);
        cd* dst = &res.Sigma_dga[(size_t)n * N];
        for (int k = 0; k < N; k++) dst[k] = sig_dmft_n + dSig_k[k] - loc_sub;
    }

    // Step 8: Adjust mu_dga to preserve exact lattice density n = 1 - p!
    // Above N_nu, Sigma_DGA(k, n) -> Sigma_DMFT(n) (which matches exact 0th & 1st moments!).
    auto calc_n_dga = [&](double mu) {
        double sig_inf = 0.5 * U * n_imp;
        double mu_eff = mu - sig_inf;
        double n_ref = 0.0;
        for (int k = 0; k < N; k++) n_ref += fermi(beta * (eps[k] - mu_eff));
        double corr = 0.0;
        for (int n = 0; n < Nw_dmft; n++) {
            double wn = (2 * n + 1) * PI * T;
            cd iwn(0.0, wn);
            if (n < N_nu) {
                const cd* sig = &res.Sigma_dga[(size_t)n * N];
                for (int k = 0; k < N; k++) {
                    cd g = 1.0 / (iwn + mu - eps[k] - sig[k]);
                    cd g0 = 1.0 / (iwn + mu_eff - eps[k]);
                    corr += 2.0 * (g.real() - g0.real());
                }
            } else {
                cd sig = get_Sig_dmft(n);
                for (int k = 0; k < N; k++) {
                    cd g = 1.0 / (iwn + mu - eps[k] - sig);
                    cd g0 = 1.0 / (iwn + mu_eff - eps[k]);
                    corr += 2.0 * (g.real() - g0.real());
                }
            }
        }
        return 2.0 * (n_ref + T * corr) / N;
    };

    double mu_lo = mu_dmft - 3.0, mu_hi = mu_dmft + 3.0;
    while (calc_n_dga(mu_lo) > n_target) mu_lo -= 3.0;
    while (calc_n_dga(mu_hi) < n_target) mu_hi += 3.0;
    for (int bi = 0; bi < 55; bi++) {
        double mid = 0.5 * (mu_lo + mu_hi);
        if (calc_n_dga(mid) < n_target) mu_lo = mid; else mu_hi = mid;
        if (mu_hi - mu_lo < 1e-10) break;
    }
    res.mu_dga = 0.5 * (mu_lo + mu_hi);

    // Step 9: Extract spin susceptibility properties & spectral diagnostics
    res.chi_s_q0.resize(N);
    for (int q = 0; q < N; q++) res.chi_s_q0[q] = 2.0 * tchi_s_lam[q_to_wedge[q]];
    int best_ix = 0, best_iy = 0;
    res.chi_s_max = -1.0;
    for (int ix = 0; ix <= L / 2; ix++)
        for (int iy = 0; iy <= ix; iy++) {
            double v = res.chi_s_q0[ix * L + iy];
            if (v > res.chi_s_max) { res.chi_s_max = v; best_ix = ix; best_iy = iy; }
        }
    res.qx_max = 2.0 * PI * best_ix / L;
    res.qy_max = 2.0 * PI * best_iy / L;
    double dq = 2.0 * PI / L;
    auto get_inv_chi = [&](int ix, int iy) {
        ix = (ix % L + L) % L; iy = (iy % L + L) % L;
        return 1.0 / res.chi_s_q0[ix * L + iy];
    };
    double c0 = get_inv_chi(best_ix, best_iy);
    double d2x = (get_inv_chi(best_ix + 1, best_iy) + get_inv_chi(best_ix - 1, best_iy) - 2.0 * c0) / (dq * dq);
    double d2y = (get_inv_chi(best_ix, best_iy + 1) + get_inv_chi(best_ix, best_iy - 1) - 2.0 * c0) / (dq * dq);
    double curv = 0.5 * (d2x + d2y);
    res.xi_curv = (curv > 0.0) ? sqrt(0.5 * curv * res.chi_s_max) : 0.0;

    int idx_AN = (L / 2) * L + 0;
    int idx_N = (L / 4) * L + (L / 4);
    res.sig_AN0 = res.Sigma_dga[idx_AN];
    res.sig_AN1 = res.Sigma_dga[N + idx_AN];
    res.sig_N0 = res.Sigma_dga[idx_N];
    res.sig_N1 = res.Sigma_dga[N + idx_N];
    double eps_VHS = dispersion(PI, 0.0, tp, tpp);
    res.eps_VHS_H = eps_VHS - res.mu_dga + 0.5 * U * n_target;
    res.eps_VHS_int = eps_VHS - res.mu_dga + res.sig_AN0.real();
    res.eps_VHS_dmft = eps_VHS - mu_dmft + Sigma_dmft[0].real();

    // Compute 8-site Gull et al. (0909.1795) sector-C and sector-B patch averages of beta * G(k, beta/2)!
    // 8-site cluster centers (Gull 0909.1795 Fig. 1):
    //   A: (0,0), D: (pi,pi), C: (pi,0) & (0,pi), B: (+/-pi/2, +/-pi/2)
    // Assign each k in [-pi, pi)^2 to nearest of the 8 cluster momenta (Voronoi/Wigner-Seitz cell in BZ!)
    const double K8[8][2] = {
        {0, 0}, {PI, PI}, {PI, 0}, {0, PI},
        {0.5*PI, 0.5*PI}, {-0.5*PI, 0.5*PI}, {0.5*PI, -0.5*PI}, {-0.5*PI, -0.5*PI}
    };
    const int K8_type[8] = {0, 3, 2, 2, 1, 1, 1, 1}; // 0=A, 1=B, 2=C, 3=D
    auto dist2_bz = [](double kx, double ky, double Kx, double Ky) {
        double dx = remainder(kx - Kx, 2.0 * PI);
        double dy = remainder(ky - Ky, 2.0 * PI);
        return dx * dx + dy * dy;
    };
    double gB_sum = 0.0, gC_sum = 0.0;
    int nB = 0, nC = 0;
    // beta * G(k, beta/2) = -2 * sum_{n>=0} (-1)^n Im[G(k, iwn)]  (CHECK: G(tau)=T sum_n e^{-iwn tau} G(iwn),
    //   e^{-i(2n+1)pi/2} = -i * (-1)^n, so G(beta/2) = 2*T*sum_{n>=0} Re[ -i*(-1)^n * (Re G + i Im G) ] = +2*T*sum_{n>=0} (-1)^n Im G(iwn)!
    //   Since Im G < 0, G(beta/2) < 0, and Gull defines positive estimator -beta * G(beta/2) = -2*sum_{n>=0} (-1)^n Im G(iwn) > 0!
    //   Subtract analytic free tail G_ref(k, iwn) = 1/(iwn - xi_eff) whose exact -beta*G_ref(beta/2) = beta / (2 * cosh(beta * xi_eff / 2))!)
    double sig_inf = 0.5 * U * n_imp;
    for (int ix = 0; ix < L; ix++) {
        double kx = 2.0 * PI * ix / L;
        for (int iy = 0; iy < L; iy++) {
            double ky = 2.0 * PI * iy / L;
            int best_c = 0; double best_d = 1e30;
            for (int c = 0; c < 8; c++) {
                double d2 = dist2_bz(kx, ky, K8[c][0], K8[c][1]);
                if (d2 < best_d) { best_d = d2; best_c = c; }
            }
            int tp_c = K8_type[best_c];
            if (tp_c != 1 && tp_c != 2) continue;
            int k = ix * L + iy;
            double xi_eff = eps[k] - (res.mu_dga - sig_inf);
            double bG_ref = (fabs(0.5 * beta * xi_eff) < 40.0) ? (beta / (2.0 * cosh(0.5 * beta * xi_eff))) : 0.0;
            double corr = 0.0;
            for (int n = 0; n < Nw_dmft; n++) {
                double wn = (2 * n + 1) * PI * T;
                cd sig = (n < N_nu) ? res.Sigma_dga[(size_t)n * N + k] : get_Sig_dmft(n);
                cd g = 1.0 / (cd(res.mu_dga - eps[k], wn) - sig);
                cd g0 = 1.0 / cd(-xi_eff, wn);
                double sgn_n = (n & 1) ? -1.0 : 1.0;
                corr += -2.0 * sgn_n * (g.imag() - g0.imag());
            }
            double val = bG_ref + corr;
            if (tp_c == 1) { gB_sum += val; nB++; }
            else { gC_sum += val; nC++; }
        }
    }
    res.betaGB_beta2 = gB_sum / max(1, nB);
    res.betaGC_beta2 = gC_sum / max(1, nC);
    return res;
}

static void run_unit_tests() {
    printf("=== TEST 1: BLAS zgemm_ U=0 exact limit ===\n");
    {
        AIM aim; aim.init(4);
        double beta = 10.0, mu = -0.3;
        vector<double> ep = {-1.5, -0.4, 0.6, 1.8}, vb = {0.4, 0.5, 0.45, 0.35};
        aim.solve(0.0, mu, ep, vb, beta);
        int N_nu = 12, M_bose = 10, Nbox = 2 * N_nu;
        vector<cd> G_imp; double n_imp, D_imp;
        aim.compute_G_and_obs(beta, 128, G_imp, n_imp, D_imp);
        vector<cd> chi_s, chi_c;
        aim.compute_local_chi2_box(beta, N_nu, M_bose, G_imp, chi_s, chi_c);
        auto get_G = [&](int n) { return (n >= 0) ? G_imp[n] : conj(G_imp[-n - 1]); };
        double max_err_s = 0.0, max_err_c = 0.0;
        for (int m = 0; m < M_bose; m++)
            for (int i1 = 0; i1 < Nbox; i1++) {
                int n1 = i1 - N_nu;
                cd chi0 = -beta * get_G(n1) * get_G(n1 + m);
                for (int i2 = 0; i2 < Nbox; i2++) {
                    cd ref = (i1 == i2) ? chi0 : cd(0.0, 0.0);
                    max_err_s = max(max_err_s, abs(chi_s[((size_t)m * Nbox + i1) * Nbox + i2] - ref));
                    max_err_c = max(max_err_c, abs(chi_c[((size_t)m * Nbox + i1) * Nbox + i2] - ref));
                }
            }
        printf("  U=0 (Nb=4, Nnu=12, Mb=10): max|chi_s-chi0|=%.3e max|chi_c-chi0|=%.3e\n", max_err_s, max_err_c);
    }
    printf("=== TEST 2: Infinite-d / local limit (Sigma_DGA == Sigma_DMFT to machine precision!) ===\n");
    {
        auto r = run_ldga(7.0, -0.15, 0.0, 0.10, 0.10, 16, 4, 12, 10, true);
        printf("  inf-d: mu_dmft=%.6f mu_dga=%.6f lam_s=%.3e lam_c=%.3e |SigAN-SigN|=%.3e\n",
               r.mu_dmft, r.mu_dga, r.lam_s, r.lam_c, abs(r.sig_AN0 - r.sig_N0));
    }
    printf("=== TEST 3: Physical 2D LDGA benchmark (U=7, t'=0, p=0.042, T=0.20, DiagMC P2 point!) ===\n");
    {
        auto r = run_ldga(7.0, 0.0, 0.0, 0.042, 0.20, 32, 4, 16, 12, false);
        printf("  P2 (U=7,t'=0,p=0.042,T=0.20): mu_dmft=%.5f mu_dga=%.5f D=%.5f bath_err=%.2e\n",
               r.mu_dmft, r.mu_dga, r.D_imp, r.bath_err);
        printf("    lam_s=%.5f lam_c=%.5f chi_max=%.3f Q=(%.3f,%.3f) xi=%.3f\n",
               r.lam_s, r.lam_c, r.chi_s_max, r.qx_max, r.qy_max, r.xi_curv);
        printf("    ImSigAN0=%.4f dImSigAN=%.4f ImSigN0=%.4f dImSigN=%.4f epsVHS_int=%.4f\n",
               r.sig_AN0.imag(), r.sig_AN0.imag() - r.sig_AN1.imag(),
               r.sig_N0.imag(), r.sig_N0.imag() - r.sig_N1.imag(), r.eps_VHS_int);
    }
}

int main(int argc, char** argv) {
    if (argc > 1 && string(argv[1]) == "--test") {
        run_unit_tests();
        return 0;
    }
    // CLI: ./ldga U tp tpp p T L Nb N_nu M_bose [dump_prefix] [bare]
    double U = (argc > 1) ? atof(argv[1]) : 7.0;
    double tp = (argc > 2) ? atof(argv[2]) : -0.15;
    double tpp = (argc > 3) ? atof(argv[3]) : 0.0;
    double p = (argc > 4) ? atof(argv[4]) : 0.10;
    double T = (argc > 5) ? atof(argv[5]) : 0.10;
    int L = (argc > 6) ? atoi(argv[6]) : 64;
    int Nb = (argc > 7) ? atoi(argv[7]) : 5;
    int N_nu = (argc > 8) ? atoi(argv[8]) : 16;
    int M_bose = (argc > 9) ? atoi(argv[9]) : 12;
    string dump_prefix = (argc > 10) ? string(argv[10]) : "";
    if (dump_prefix == "-") dump_prefix = "";
    bool use_schur = !(argc > 11 && string(argv[11]) == "bare");

    auto r = run_ldga(U, tp, tpp, p, T, L, Nb, N_nu, M_bose, false, use_schur);
    printf("LDGA U=%.4f tp=%.4f tpp=%.4f p=%.4f T=%.4f L=%d Nb=%d Nnu=%d Mb=%d "
           "mu_dmft=%.5f mu_dga=%.5f D=%.5f bath_err=%.2e lam_s=%.5f lam_c=%.5f "
           "chi_max=%.4f Q=(%.4f,%.4f) xi=%.4f "
           "epsVHS_H=%.5f epsVHS_int=%.5f epsVHS_dmft=%.5f "
           "ReSigAN0=%.5f ImSigAN0=%.5f dImSigAN=%.5f ImSigN0=%.5f dImSigN=%.5f "
           "bGC=%.5f bGB=%.5f\n",
           U, tp, tpp, p, T, L, Nb, N_nu, M_bose,
           r.mu_dmft, r.mu_dga, r.D_imp, r.bath_err, r.lam_s, r.lam_c,
           r.chi_s_max, r.qx_max, r.qy_max, r.xi_curv,
           r.eps_VHS_H, r.eps_VHS_int, r.eps_VHS_dmft,
           r.sig_AN0.real(), r.sig_AN0.imag(), r.sig_AN0.imag() - r.sig_AN1.imag(),
           r.sig_N0.imag(), r.sig_N0.imag() - r.sig_N1.imag(),
           r.betaGC_beta2, r.betaGB_beta2);

    if (!dump_prefix.empty()) {
        int N = L * L;
        string fn = dump_prefix + "_sig.txt";
        FILE* fp = fopen(fn.c_str(), "w");
        fprintf(fp, "# U=%.6f tp=%.6f tpp=%.6f p=%.6f T=%.6f L=%d Nb=%d Nnu=%d Mb=%d mu_dga=%.8f mu_dmft=%.8f D=%.8f xi=%.6f chi_max=%.6f qx=%.6f qy=%.6f bGC=%.6f bGB=%.6f\n",
                U, tp, tpp, p, T, L, Nb, N_nu, M_bose, r.mu_dga, r.mu_dmft, r.D_imp, r.xi_curv, r.chi_s_max, r.qx_max, r.qy_max, r.betaGC_beta2, r.betaGB_beta2);
        auto dump_k = [&](const char* label, int ix, int iy) {
            int idx = ix * L + iy;
            double kx = 2.0 * PI * ix / L, ky = 2.0 * PI * iy / L;
            double ek = dispersion(kx, ky, tp, tpp);
            fprintf(fp, "K %s %d %d %.8f %.8f %.8f", label, ix, iy, kx, ky, ek);
            for (int m = 0; m < N_nu; m++) {
                cd s = r.Sigma_dga[(size_t)m * N + idx];
                fprintf(fp, " %.8e %.8e", s.real(), s.imag());
            }
            fprintf(fp, "\n");
        };
        for (int ix = 0; ix <= L / 2; ix++) dump_k("GX", ix, 0);
        for (int iy = 1; iy <= L / 2; iy++) dump_k("XM", L / 2, iy);
        for (int j = 0; j <= L / 2; j++) dump_k("GM", j, j);
        fclose(fp);
    }
    return 0;
}
