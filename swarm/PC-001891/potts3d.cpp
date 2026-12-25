// Fast 3D 3-state ferromagnetic Potts model (weakly first-order crystal-like ordering baseline).
// H = -J sum_{<ij>} delta_{s_i, s_j}, s_i in {0,1,2}. Known T_c ~ 1.8163 J (weakly 1st-order!).
// Measures the exact same observables as coulomb_mc.cpp: c_v, S(k), C(t), P(t), chi_4^(Q)(t),
// chi_4^(P)(t), chi_T^stat(t), exact Berthier-Biroli bounds, and order parameter |m|^2.
//
// Compile: g++ -O3 -march=native -std=c++17 potts3d.cpp -o potts3d
// Usage:   ./potts3d L T eq_sw prod_sw nblocks seed out.json
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; s = x;
        return x * 2685821657736338717ULL;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return (int)((next() >> 16) % (uint64_t)n); }
};

int main(int argc, char** argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s L T eq_sw prod_sw nblocks seed out.json\n", argv[0]);
        return 1;
    }
    int L = atoi(argv[1]);
    double T = atof(argv[2]);
    int eq_sw = atoi(argv[3]);
    int prod_sw = atoi(argv[4]);
    int nblocks = atoi(argv[5]);
    uint64_t seed = strtoull(argv[6], nullptr, 10);
    std::string outpath = argv[7];

    int N = L * L * L;
    double beta = 1.0 / T;
    // Precompute exp(-beta * dE) for dE in {-6..6}
    double exptab[13];
    for (int d = -6; d <= 6; ++d) exptab[d + 6] = std::exp(-beta * (double)d);

    std::vector<int> nbs(N * 6);
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y)
            for (int z = 0; z < L; ++z) {
                int i = (x * L + y) * L + z;
                nbs[6*i+0] = (((x+1)%L)*L+y)*L+z;
                nbs[6*i+1] = (((x+L-1)%L)*L+y)*L+z;
                nbs[6*i+2] = (x*L+((y+1)%L))*L+z;
                nbs[6*i+3] = (x*L+((y+L-1)%L))*L+z;
                nbs[6*i+4] = (x*L+y)*L+((z+1)%L);
                nbs[6*i+5] = (x*L+y)*L+((z+L-1)%L);
            }

    RNG rng(seed);
    std::vector<int8_t> S(N);
    // Initialize disordered (high-T liquid) so we stay on the metastable supercooled branch near T_c!
    for (int i = 0; i < N; ++i) S[i] = (int8_t)rng.randint(3);
    int E = 0;
    for (int i = 0; i < N; ++i)
        for (int m = 0; m < 6; ++m) if (S[i] == S[nbs[6*i+m]]) E -= 1;
    E /= 2; // each bond once

    auto sweep = [&](std::vector<uint8_t>* fl) {
        for (int step = 0; step < N; ++step) {
            int i = rng.randint(N);
            int si = S[i];
            int sn = (si + 1 + rng.randint(2)) % 3;
            int cnt_old = 0, cnt_new = 0;
            const int* nb = &nbs[6*i];
            for (int m = 0; m < 6; ++m) { int sj = S[nb[m]]; cnt_old += (sj == si); cnt_new += (sj == sn); }
            int dE = cnt_old - cnt_new; // H = -sum delta
            if (dE <= 0 || rng.uniform() < exptab[dE + 6]) {
                S[i] = (int8_t)sn; E += dE;
                if (fl) (*fl)[i] = 1;
            }
        }
    };

    for (int t = 0; t < eq_sw; ++t) sweep(nullptr);

    // Lags
    int max_lag = std::max(1, prod_sw / 2);
    std::vector<int> lags;
    for (int l = 1; l <= max_lag; ) {
        lags.push_back(l);
        int nl = (int)std::ceil(l * 1.25);
        l = (nl > l) ? nl : l + 1;
    }
    int nlag = (int)lags.size();
    int buf_cap = max_lag + 1;
    std::vector<std::vector<int8_t>> Sbuf(buf_cap, std::vector<int8_t>(N));
    std::vector<double> Ebuf(buf_cap, 0.0);
    std::vector<int> last_flip(N, -1);
    std::vector<uint8_t> flipped(N, 0);

    // Track 3-state Potts order parameter m^2 = (3 max_a N_a/N - 1)/2
    // Standard Potts overlap: q_i(t) = (3 delta_{S_i(0), S_i(t)} - 1) / 2 in [-0.5, 1], zero mean when disordered!
    struct BlockAcc {
        double sum_e=0, sum_e2=0, sum_m2=0, sum_chi0=0, ne=0;
        std::vector<double> sumQ, sumQ2, sumEQ, sumP, sumP2, sumEP, sumCE, sumE0, sumE02, sumEt, sumEt2, cnt;
        void init(int nlag) {
            sumQ.assign(nlag,0); sumQ2.assign(nlag,0); sumEQ.assign(nlag,0);
            sumP.assign(nlag,0); sumP2.assign(nlag,0); sumEP.assign(nlag,0);
            sumCE.assign(nlag,0); sumE0.assign(nlag,0); sumE02.assign(nlag,0);
            sumEt.assign(nlag,0); sumEt2.assign(nlag,0); cnt.assign(nlag,0);
        }
    };
    std::vector<BlockAcc> blocks(nblocks);
    for (int b = 0; b < nblocks; ++b) blocks[b].init(nlag);

    for (int b = 0; b < nblocks; ++b) {
        BlockAcc& B = blocks[b];
        std::fill(last_flip.begin(), last_flip.end(), -1);
        for (int t = 0; t < prod_sw; ++t) {
            std::fill(flipped.begin(), flipped.end(), 0);
            sweep(&flipped);
            for (int i = 0; i < N; ++i) if (flipped[i]) last_flip[i] = t;
            double e = (double)E / N;
            B.sum_e += e; B.sum_e2 += e * e; B.ne += 1.0;
            int cnts[3] = {0,0,0};
            for (int i = 0; i < N; ++i) cnts[S[i]]++;
            // |M|^2 / N where M = sum e^{i 2pi S_i / 3}: |M|^2 = (c0^2+c1^2+c2^2 - c0c1 - c1c2 - c2c0)
            double m2 = (double)(cnts[0]*cnts[0] + cnts[1]*cnts[1] + cnts[2]*cnts[2]
                        - cnts[0]*cnts[1] - cnts[1]*cnts[2] - cnts[2]*cnts[0]) / (double)N;
            B.sum_chi0 += m2;
            B.sum_m2 += m2 / (double)N;

            int slot = t % buf_cap;
            std::memcpy(Sbuf[slot].data(), S.data(), N);
            Ebuf[slot] = (double)E;

            for (int il = 0; il < nlag; ++il) {
                int lag = lags[il];
                if (t < lag) continue;
                int stride = std::max(1, std::min(lag / 4, prod_sw / 120));
                if ((t - lag) % stride != 0) continue;
                int t0 = t - lag;
                int s0 = t0 % buf_cap;
                const int8_t* a = Sbuf[s0].data();
                const int8_t* c = Sbuf[slot].data();
                int same = 0, pers = 0;
                for (int i = 0; i < N; ++i) { same += (a[i] == c[i]); pers += (last_flip[i] <= t0); }
                double qv = (1.5 * same / N) - 0.5;
                double pv = (double)pers / N;
                double e0 = Ebuf[s0], et = Ebuf[slot];
                B.sumQ[il] += qv; B.sumQ2[il] += qv * qv; B.sumEQ[il] += e0 * qv;
                B.sumP[il] += pv; B.sumP2[il] += pv * pv; B.sumEP[il] += e0 * pv;
                B.sumE0[il] += e0; B.sumE02[il] += e0 * e0; B.sumEt[il] += et; B.sumEt2[il] += et * et;
                B.sumCE[il] += e0 * et; B.cnt[il] += 1.0;
            }
        }
    }

    auto mean_se = [&](const std::vector<double>& v) -> std::pair<double, double> {
        int m = (int)v.size();
        double s = 0; for (double x : v) s += x; s /= m;
        if (m < 2) return {s, 0.0};
        double ss = 0; for (double x : v) ss += (x - s) * (x - s);
        return {s, std::sqrt(ss / (m * (m - 1)))};
    };
    std::vector<double> bv_e(nblocks), bv_cv(nblocks), bv_m2(nblocks), bv_chi0(nblocks);
    for (int b = 0; b < nblocks; ++b) {
        const auto& B = blocks[b];
        double em = B.sum_e / B.ne;
        bv_e[b] = em; bv_cv[b] = (B.sum_e2 / B.ne - em * em) * N / (T * T);
        bv_m2[b] = B.sum_m2 / B.ne; bv_chi0[b] = B.sum_chi0 / B.ne;
    }
    auto [e_m, e_se] = mean_se(bv_e);
    auto [cv_m, cv_se] = mean_se(bv_cv);
    auto [m2_m, m2_se] = mean_se(bv_m2);
    auto [c0_m, c0_se] = mean_se(bv_chi0);

    std::vector<int> vl;
    for (int il = 0; il < nlag; ++il) {
        bool ok = true; for (int b = 0; b < nblocks; ++b) if (blocks[b].cnt[il] < 1) ok = false;
        if (ok) vl.push_back(il);
    }
    FILE* f = fopen(outpath.c_str(), "w");
    fprintf(f, "{\n  \"model\": \"potts3d\", \"L\": %d, \"N\": %d, \"T\": %.6f, \"eq_sw\": %d, \"prod_sw\": %d, \"nblocks\": %d, \"seed\": %llu,\n",
            L, N, T, eq_sw, prod_sw, nblocks, (unsigned long long)seed);
    fprintf(f, "  \"e\": %.8f, \"e_se\": %.8f, \"cv\": %.8f, \"cv_se\": %.8f, \"m2\": %.6f, \"chi0\": %.6f, \"chi0_se\": %.6f,\n",
            e_m, e_se, cv_m, cv_se, m2_m, c0_m, c0_se);
    auto pa = [&](const char* nm, const std::vector<double>& a) {
        fprintf(f, "  \"%s\": [", nm);
        for (size_t i = 0; i < a.size(); ++i) fprintf(f, "%s%.7g", i?",":"", a[i]);
        fprintf(f, "]");
    };
    fprintf(f, "  \"lags\": [");
    for (size_t k = 0; k < vl.size(); ++k) fprintf(f, "%s%d", k?",":"", lags[vl[k]]);
    fprintf(f, "],\n");
    std::vector<double> oC, oc4Q, oBBQ, oP, oc4P, oBBP, oCE, ocTsQ, ocTsP, oc4Qse, oc4Pse;
    for (int il : vl) {
        std::vector<double> bC(nblocks), bc4Q(nblocks), bcTQ(nblocks), bP(nblocks), bc4P(nblocks), bcTP(nblocks);
        double pe0=0,pe02=0,pet=0,pet2=0,pe0et=0,pc=0;
        for (int b = 0; b < nblocks; ++b) {
            const auto& B = blocks[b]; double cnt = B.cnt[il];
            double qm=B.sumQ[il]/cnt, q2=B.sumQ2[il]/cnt, pm=B.sumP[il]/cnt, p2=B.sumP2[il]/cnt;
            double e0m=B.sumE0[il]/cnt;
            bC[b]=qm; bc4Q[b]=N*(q2-qm*qm); bcTQ[b]=(B.sumEQ[il]/cnt-e0m*qm)/(T*T);
            bP[b]=pm; bc4P[b]=N*(p2-pm*pm); bcTP[b]=(B.sumEP[il]/cnt-e0m*pm)/(T*T);
            pe0+=B.sumE0[il]; pe02+=B.sumE02[il]; pet+=B.sumEt[il]; pet2+=B.sumEt2[il]; pe0et+=B.sumCE[il]; pc+=cnt;
        }
        auto [Cm, _1]=mean_se(bC); auto [c4Qm, c4Qse]=mean_se(bc4Q); auto [cTQm, _2]=mean_se(bcTQ);
        auto [Pm, _3]=mean_se(bP); auto [c4Pm, c4Pse]=mean_se(bc4P); auto [cTPm, _4]=mean_se(bcTP);
        double e0m=pe0/pc, etm=pet/pc;
        double v0=std::max(0.0, pe02/pc-e0m*e0m), vt=std::max(0.0, pet2/pc-etm*etm);
        double CEm=(v0>1e-12&&vt>1e-12)?((pe0et/pc-e0m*etm)/std::sqrt(v0*vt)):0.0;
        double bbQ=(cv_m>1e-12)?(T*T*cTQm*cTQm/cv_m):0.0, bbP=(cv_m>1e-12)?(T*T*cTPm*cTPm/cv_m):0.0;
        oC.push_back(Cm); oc4Q.push_back(c4Qm); oc4Qse.push_back(c4Qse); ocTsQ.push_back(cTQm); oBBQ.push_back(bbQ);
        oP.push_back(Pm); oc4P.push_back(c4Pm); oc4Pse.push_back(c4Pse); ocTsP.push_back(cTPm); oBBP.push_back(bbP); oCE.push_back(CEm);
    }
    pa("C", oC); fprintf(f, ",\n"); pa("chi4Q", oc4Q); fprintf(f, ",\n"); pa("chi4Q_se", oc4Qse); fprintf(f, ",\n");
    pa("chiTsQ", ocTsQ); fprintf(f, ",\n"); pa("BBQ", oBBQ); fprintf(f, ",\n"); pa("CE", oCE); fprintf(f, ",\n");
    pa("P", oP); fprintf(f, ",\n"); pa("chi4P", oc4P); fprintf(f, ",\n"); pa("chi4P_se", oc4Pse); fprintf(f, ",\n");
    pa("chiTsP", ocTsP); fprintf(f, ",\n"); pa("BBP", oBBP); fprintf(f, "\n}\n"); fclose(f);

    int ip=0, iq=0;
    for (size_t k=1;k<oc4P.size();++k) if (oc4P[k]>oc4P[ip]) ip=(int)k;
    for (size_t k=1;k<oc4Q.size();++k) if (oc4Q[k]>oc4Q[iq]) iq=(int)k;
    printf("POTTS L=%d T=%.4f e=%.4f(%.4f) cv=%.4f(%.4f) m2=%.4f chi0=%.1f c4P=%.2f@%d(BB=%.2f) c4Q=%.2f@%d(BB=%.2f)\n",
           L, T, e_m, e_se, cv_m, cv_se, m2_m, c0_m, oc4P[ip], lags[vl[ip]], oBBP[ip], oc4Q[iq], lags[vl[iq]], oBBQ[iq]);
    return 0;
}
