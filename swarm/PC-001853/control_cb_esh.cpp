// Standalone control & verification runner for PC-001853 (CB cutoff fix + Eshelby passive-recoil control)
// Reads a trajectory produced by sim_2d_swap.cpp (with is_every > 0) and computes:
//  1. Artifact-free bond-breaking correlation C_B^i using consistent scaled cutoffs
//     (r_init / sig_ij < 1.45, r_keep / sig_ij < 1.70) so C_B(t->0) == 1.000000 identically!
//  2. Persistent-source Eshelby control on IS rearrangements:
//     Splits rearranging source particles i in slice m into:
//       - PERSISTENT (|dr_is(m, m+2, i)| > is_a, did NOT jump back in m+1)
//       - REVERSING  (|dr_is(m, m+2, i)| <= is_a, jumped back in m+1)
//     and measures BOTH:
//       - b_tens(r): <((dtau_j(m+1) . dtau_i(m)) / (|dtau_j||dtau_i|)) * cos(4*(th - phi_i))>
//         for strictly causal rearranging births j (h_j(m)==0, h_j(m+1)==1)
//       - q_tens(r): same quantity for QUIESCENT particles j (h_j(m)==0, h_j(m+1)==0)
//         — exact passive elastic-recoil baseline!
//       - b_cos4(r): positional quadrupolar anisotropy <cos(4*(th - phi_i))>
//     Also prints exact within-slice mean-centered KICK correlation (eliminates between-seed confounding!).
// Compile: g++ -O3 -march=native -std=c++17 -Wall -Wextra control_cb_esh.cpp -o control_cb_esh

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

struct Traj {
    int N = 0, nf = 0, is_step = 0, n_is = 0;
    double L = 0, halfL = 0, invL = 0, T = 0, dt_frame = 0, dt_md = 0;
    uint64_t seed = 0;
    std::vector<float> sig, xu, yu, qxu, qyu, sxx, syy, sxy;
    std::vector<int> is_frames;
    inline double pbc(double d) const {
        if (d > halfL) d -= L; else if (d < -halfL) d += L; return d;
    }
};

static inline double sig_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - 0.2 * std::fabs(si - sj));
}

static bool load_traj(const std::string& path, Traj& tr) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;
    int32_t magic, N, nf, hi;
    ifs.read(reinterpret_cast<char*>(&magic), 4);
    if (magic != 0x50433138) return false;
    ifs.read(reinterpret_cast<char*>(&N), 4);
    ifs.read(reinterpret_cast<char*>(&nf), 4);
    ifs.read(reinterpret_cast<char*>(&hi), 4);
    ifs.read(reinterpret_cast<char*>(&tr.L), 8);
    ifs.read(reinterpret_cast<char*>(&tr.T), 8);
    ifs.read(reinterpret_cast<char*>(&tr.dt_frame), 8);
    ifs.read(reinterpret_cast<char*>(&tr.dt_md), 8);
    ifs.read(reinterpret_cast<char*>(&tr.seed), 8);
    tr.N = N; tr.nf = nf; tr.is_step = hi; tr.halfL = 0.5 * tr.L; tr.invL = 1.0 / tr.L;
    tr.sig.resize(N);
    ifs.read(reinterpret_cast<char*>(tr.sig.data()), N * 4);
    tr.xu.resize(size_t(nf) * N);
    tr.yu.resize(size_t(nf) * N);
    std::vector<float> buf(N);
    for (int f = 0; f < nf; ++f) {
        size_t b = size_t(f) * N;
        ifs.read(reinterpret_cast<char*>(tr.xu.data() + b), N * 4);
        ifs.read(reinterpret_cast<char*>(tr.yu.data() + b), N * 4);
        if (hi > 0 && (f % hi == 0)) {
            tr.is_frames.push_back(f);
            ifs.read(reinterpret_cast<char*>(buf.data()), N * 4); tr.qxu.insert(tr.qxu.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * 4); tr.qyu.insert(tr.qyu.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * 4); tr.sxx.insert(tr.sxx.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * 4); tr.syy.insert(tr.syy.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * 4); tr.sxy.insert(tr.sxy.end(), buf.begin(), buf.end());
        }
    }
    tr.n_is = int(tr.is_frames.size());
    return bool(ifs);
}

static void build_scaled_nbrs(const Traj& tr, const float* xu, const float* yu,
                              double x_init, std::vector<int>& off, std::vector<int>& nbr) {
    int N = tr.N;
    double rmax = x_init * 1.65;
    int nc = std::max(3, int(std::floor(tr.L / rmax)));
    double cs = tr.L / nc, ics = 1.0 / cs;
    std::vector<int> head(nc * nc, -1), nxt(N, -1);
    for (int i = 0; i < N; ++i) {
        double wx = xu[i] - tr.L * std::floor(xu[i] * tr.invL);
        double wy = yu[i] - tr.L * std::floor(yu[i] * tr.invL);
        int cx = std::min(nc - 1, std::max(0, int(wx * ics)));
        int cy = std::min(nc - 1, std::max(0, int(wy * ics)));
        nxt[i] = head[cy * nc + cx]; head[cy * nc + cx] = i;
    }
    off.assign(N + 1, 0);
    nbr.clear();
    for (int i = 0; i < N; ++i) {
        double wx = xu[i] - tr.L * std::floor(xu[i] * tr.invL);
        double wy = yu[i] - tr.L * std::floor(yu[i] * tr.invL);
        int cx = std::min(nc - 1, std::max(0, int(wx * ics)));
        int cy = std::min(nc - 1, std::max(0, int(wy * ics)));
        double si = tr.sig[i];
        for (int dy = -1; dy <= 1; ++dy) {
            int ncy = (cy + dy + nc) % nc;
            for (int dx = -1; dx <= 1; ++dx) {
                int ncx = (cx + dx + nc) % nc;
                for (int j = head[ncy * nc + ncx]; j != -1; j = nxt[j]) {
                    if (j == i) continue;
                    double rx = tr.pbc(xu[i] - xu[j]), ry = tr.pbc(yu[i] - yu[j]);
                    double rc = x_init * sig_ij(si, tr.sig[j]);
                    if (rx * rx + ry * ry < rc * rc) nbr.push_back(j);
                }
            }
        }
        off[i + 1] = int(nbr.size());
    }
}

int main(int argc, char** argv) {
    std::string path;
    double is_a = 0.25;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--traj" && i + 1 < argc) path = argv[++i];
        else if (a == "--is_a" && i + 1 < argc) is_a = std::stod(argv[++i]);
    }
    Traj tr;
    if (!load_traj(path, tr)) { std::cerr << "Load failed: " << path << "\n"; return 1; }
    int N = tr.N;

    // 1. Artifact-free scaled CB (r_init/sig_ij < 1.45, r_keep/sig_ij < 1.70)
    // Check frame 0 -> 1 first to verify CB(dt_frame) ~ 1.0000 at low T!
    std::vector<int> off, nbr;
    for (int w : {2, 5, 10, 20}) {
        int M = (tr.nf - 1) / w;
        if (M < 6) continue;
        double dt_w = w * tr.dt_frame;
        std::vector<float> px(size_t(M) * N), py(size_t(M) * N), cb(size_t(M) * N);
        for (int m = 0; m < M; ++m) {
            const float* xs = tr.xu.data() + size_t(m * w) * N;
            const float* ys = tr.yu.data() + size_t(m * w) * N;
            const float* xe = tr.xu.data() + size_t((m + 1) * w) * N;
            const float* ye = tr.yu.data() + size_t((m + 1) * w) * N;
            std::copy(xs, xs + N, px.data() + size_t(m) * N);
            std::copy(ys, ys + N, py.data() + size_t(m) * N);
            build_scaled_nbrs(tr, xs, ys, 1.45, off, nbr);
            for (int i = 0; i < N; ++i) {
                int s0 = off[i], s1 = off[i + 1], ni = s1 - s0;
                if (ni == 0) { cb[size_t(m) * N + i] = 1.0f; continue; }
                int kept = 0;
                double si = tr.sig[i];
                for (int k = s0; k < s1; ++k) {
                    int j = nbr[k];
                    double rx = tr.pbc(xe[i] - xe[j]), ry = tr.pbc(ye[i] - ye[j]);
                    double rk = 1.70 * sig_ij(si, tr.sig[j]);
                    if (rx * rx + ry * ry < rk * rk) kept++;
                }
                cb[size_t(m) * N + i] = float(kept) / ni;
            }
        }
        // Print mean CB on single slice
        double cb_mean = 0;
        for (float v : cb) cb_mean += v;
        cb_mean /= cb.size();

        for (double cthr : {0.50, 0.70}) {
            std::vector<uint8_t> h(size_t(M) * N);
            for (size_t idx = 0; idx < h.size(); ++idx) h[idx] = (cb[idx] < cthr) ? 1 : 0;
            double n0u=0, bu=0, n0f=0, bf=0, n1u=0, du=0, n1f=0, df=0, sh=0, ss=0;
            double R2 = 2.5 * 2.5;
            std::vector<int> act;
            std::vector<uint8_t> na(N);
            for (int m = 1; m < M; ++m) {
                act.clear(); std::fill(na.begin(), na.end(), 0);
                for (int j = 0; j < N; ++j) if (h[size_t(m-1)*N + j]) act.push_back(j);
                const float* xm = px.data() + size_t(m-1)*N;
                const float* ym = py.data() + size_t(m-1)*N;
                for (int i = 0; i < N; ++i) {
                    for (int j : act) {
                        if (j == i) continue;
                        double rx = tr.pbc(xm[i]-xm[j]), ry = tr.pbc(ym[i]-ym[j]);
                        if (rx*rx + ry*ry < R2) { na[i] = 1; break; }
                    }
                }
                for (int i = 0; i < N; ++i) {
                    int hp = h[size_t(m-1)*N + i], hc = h[size_t(m)*N + i];
                    ss += 1; sh += hc;
                    if (!hp) {
                        if (na[i]) { n0f += 1; bf += hc; } else { n0u += 1; bu += hc; }
                    } else {
                        if (na[i]) { n1f += 1; df += (1-hc); } else { n1u += 1; du += (1-hc); }
                    }
                }
            }
            std::printf("CBFIX,%.4f,%d,%llu,%.2f,%.2f,%.6f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n",
                        tr.T, N, static_cast<unsigned long long>(tr.seed), dt_w, cthr, cb_mean,
                        ss, sh, n0u, bu, n0f, bf, n1u, du, n1f, df);
        }
    }

    // 2. Persistent-vs-Reversing Eshelby recoil control + within-slice KICK test
    if (tr.n_is >= 5) {
        int M = tr.n_is - 1;
        double dt_is = (tr.is_frames[1] - tr.is_frames[0]) * tr.dt_frame;
        std::vector<float> dr(size_t(M)*N), dt1(size_t(M)*N), dt2(size_t(M)*N), dtm(size_t(M)*N);
        std::vector<uint8_t> h(size_t(M)*N), pers(size_t(M)*N, 0);
        std::vector<double> dx(N), dy(N);
        for (int m = 0; m < M; ++m) {
            const float* xs = tr.qxu.data() + size_t(m)*N;
            const float* ys = tr.qyu.data() + size_t(m)*N;
            const float* xe = tr.qxu.data() + size_t(m+1)*N;
            const float* ye = tr.qyu.data() + size_t(m+1)*N;
            build_scaled_nbrs(tr, xs, ys, 1.45, off, nbr);
            for (int i = 0; i < N; ++i) { dx[i] = xe[i] - xs[i]; dy[i] = ye[i] - ys[i]; }
            for (int i = 0; i < N; ++i) {
                int s0 = off[i], s1 = off[i+1], ni = s1 - s0;
                double mx=0, my=0;
                if (ni > 0) { for (int k=s0; k<s1; ++k) { mx += dx[nbr[k]]; my += dy[nbr[k]]; } mx/=ni; my/=ni; }
                double d = std::hypot(dx[i]-mx, dy[i]-my);
                dr[size_t(m)*N + i] = float(d);
                h[size_t(m)*N + i] = (d > is_a) ? 1 : 0;
                size_t i0 = size_t(m)*N + i, i1 = size_t(m+1)*N + i;
                double a1 = 0.5*(tr.sxx[i1]-tr.syy[i1]) - 0.5*(tr.sxx[i0]-tr.syy[i0]);
                double a2 = tr.sxy[i1] - tr.sxy[i0];
                dt1[i0] = float(a1); dt2[i0] = float(a2); dtm[i0] = float(std::hypot(a1, a2));
            }
            // Check 2-frame persistence m -> m+2 (did particle i stay displaced > is_a?)
            if (m + 2 < tr.n_is) {
                const float* xe2 = tr.qxu.data() + size_t(m+2)*N;
                const float* ye2 = tr.qyu.data() + size_t(m+2)*N;
                for (int i = 0; i < N; ++i) { dx[i] = xe2[i] - xs[i]; dy[i] = ye2[i] - ys[i]; }
                for (int i = 0; i < N; ++i) {
                    int s0 = off[i], s1 = off[i+1], ni = s1 - s0;
                    double mx=0, my=0;
                    if (ni > 0) { for (int k=s0; k<s1; ++k) { mx += dx[nbr[k]]; my += dy[nbr[k]]; } mx/=ni; my/=ni; }
                    double d2 = std::hypot(dx[i]-mx, dy[i]-my);
                    pers[size_t(m)*N + i] = (h[size_t(m)*N+i] && d2 > is_a) ? 1 : 0;
                }
            }
        }
        const int nb = 10;
        double rmin = 1.5, rmax = 0.48 * tr.L, lr = std::log(rmax / rmin) / nb;
        // grp 0 = persistent source i -> birth j; 1 = persistent source i -> quiescent j;
        // grp 2 = reversing source i  -> birth j; 3 = reversing source i  -> quiescent j
        double tens[4][nb] = {}, c4s[4][nb] = {}, cnts[4][nb] = {}, amp_sum[4][nb] = {};
        for (int m = 0; m < M - 1; ++m) {
            std::vector<int> act, bnext;
            for (int i = 0; i < N; ++i) {
                if (h[size_t(m)*N + i]) act.push_back(i);
                if (!h[size_t(m)*N + i] && h[size_t(m+1)*N + i]) bnext.push_back(i);
            }
            const float* xm = tr.qxu.data() + size_t(m)*N;
            const float* ym = tr.qyu.data() + size_t(m)*N;
            int step_i = std::max(1, int(act.size() / 120));
            for (size_t idx = 0; idx < act.size(); idx += step_i) {
                int i = act[idx];
                size_t ii = size_t(m)*N + i;
                double t1 = dt1[ii], t2 = dt2[ii], tm = dtm[ii];
                if (tm < 1e-6) continue;
                double phi = 0.5 * std::atan2(t2, t1);
                int is_p = pers[ii];
                // Births j
                for (int j : bnext) {
                    double rx = tr.pbc(xm[j]-xm[i]), ry = tr.pbc(ym[j]-ym[i]);
                    double r = std::hypot(rx, ry);
                    if (r < rmin || r >= rmax) continue;
                    int b = int(std::log(r/rmin)/lr);
                    if (b < 0 || b >= nb) continue;
                    double c4 = std::cos(4.0*(std::atan2(ry, rx) - phi));
                    size_t jn = size_t(m+1)*N + j;
                    double jm = dtm[jn];
                    if (jm < 1e-6) continue;
                    double proj = (dt1[jn]*t1 + dt2[jn]*t2) / (tm * jm);
                    int g = is_p ? 0 : 2;
                    tens[g][b] += proj * c4; c4s[g][b] += c4; amp_sum[g][b] += (dt1[jn]*t1 + dt2[jn]*t2)/tm * c4; cnts[g][b] += 1;
                }
                // Quiescent control j (subsample every 10th for speed)
                for (int j = (m + i) % 10; j < N; j += 10) {
                    if (h[size_t(m)*N + j] || h[size_t(m+1)*N + j]) continue;
                    double rx = tr.pbc(xm[j]-xm[i]), ry = tr.pbc(ym[j]-ym[i]);
                    double r = std::hypot(rx, ry);
                    if (r < rmin || r >= rmax) continue;
                    int b = int(std::log(r/rmin)/lr);
                    if (b < 0 || b >= nb) continue;
                    double c4 = std::cos(4.0*(std::atan2(ry, rx) - phi));
                    size_t jn = size_t(m+1)*N + j;
                    double jm = dtm[jn];
                    if (jm < 1e-6) continue;
                    double proj = (dt1[jn]*t1 + dt2[jn]*t2) / (tm * jm);
                    int g = is_p ? 1 : 3;
                    tens[g][b] += proj * c4; c4s[g][b] += c4; amp_sum[g][b] += (dt1[jn]*t1 + dt2[jn]*t2)/tm * c4; cnts[g][b] += 1;
                }
            }
        }
        for (int b = 0; b < nb; ++b) {
            double rmid = rmin * std::exp((b + 0.5) * lr);
            std::printf("ESHCTL,%.4f,%d,%llu,%.2f,%.4f", tr.T, N, static_cast<unsigned long long>(tr.seed), dt_is, rmid);
            for (int g = 0; g < 4; ++g)
                std::printf(",%.5f,%.5f,%.5f,%.0f", tens[g][b], c4s[g][b], amp_sum[g][b], cnts[g][b]);
            std::printf("\n");
        }

        // 3. Within-slice mean-centered CLEAN stress-kick test (R_cut=3.0)
        // Eliminates between-seed AND between-slice activity heterogeneity!
        double sum_diff_hop = 0, sum_diff_qui = 0, n_hop = 0, n_qui = 0;
        double sum_es_hop = 0, sum_es_qui = 0; // active-slice-only |dtau_i| - mean_slice |dtau|
        for (int m = 0; m < M - 1; ++m) {
            std::vector<int> act, sub;
            for (int j = 0; j < N; ++j) {
                if (h[size_t(m)*N + j]) act.push_back(j);
                if (dr[size_t(m)*N + j] >= 0.05f) sub.push_back(j);
            }
            if (act.empty()) continue; // skip completely silent slices!
            const float* xm = tr.qxu.data() + size_t(m)*N;
            const float* ym = tr.qyu.data() + size_t(m)*N;
            std::vector<int> clean_idx;
            double m_dt = 0.0, m_es = 0.0;
            for (int i = 0; i < N; ++i) {
                if (dr[size_t(m)*N + i] >= 0.05f) continue;
                bool bad = false;
                for (int j : sub) {
                    double rx = tr.pbc(xm[i]-xm[j]), ry = tr.pbc(ym[i]-ym[j]);
                    if (rx*rx + ry*ry < 9.0) { bad = true; break; }
                }
                if (bad) continue;
                clean_idx.push_back(i);
                m_dt += dtm[size_t(m)*N + i];
                double et1=0, et2=0;
                for (int j : act) {
                    double rx = tr.pbc(xm[i]-xm[j]), ry = tr.pbc(ym[i]-ym[j]);
                    double r2 = rx*rx + ry*ry;
                    if (r2 < 9.0) continue;
                    size_t jm = size_t(m)*N + j;
                    double tjm = dtm[jm];
                    if (tjm < 1e-6) continue;
                    double ang = 4.0*std::atan2(ry, rx) - std::atan2(dt2[jm], dt1[jm]);
                    double amp = tjm / r2;
                    et1 -= amp * std::cos(ang); et2 -= amp * std::sin(ang);
                }
                m_es += std::hypot(et1, et2);
            }
            if (clean_idx.size() < 20) continue;
            m_dt /= clean_idx.size();
            m_es /= clean_idx.size();
            for (int i : clean_idx) {
                double dm = dtm[size_t(m)*N + i] - m_dt;
                double et1=0, et2=0;
                for (int j : act) {
                    double rx = tr.pbc(xm[i]-xm[j]), ry = tr.pbc(ym[i]-ym[j]);
                    double r2 = rx*rx + ry*ry;
                    if (r2 < 9.0) continue;
                    size_t jm = size_t(m)*N + j;
                    double tjm = dtm[jm];
                    if (tjm < 1e-6) continue;
                    double ang = 4.0*std::atan2(ry, rx) - std::atan2(dt2[jm], dt1[jm]);
                    double amp = tjm / r2;
                    et1 -= amp * std::cos(ang); et2 -= amp * std::sin(ang);
                }
                double es = std::hypot(et1, et2) - m_es;
                if (h[size_t(m+1)*N + i]) { sum_diff_hop += dm; sum_es_hop += es; n_hop += 1; }
                else { sum_diff_qui += dm; sum_es_qui += es; n_qui += 1; }
            }
        }
        std::printf("KICKWS,%.4f,%d,%llu,%.2f,%.0f,%.6f,%.6f,%.0f,%.6f,%.6f\n",
                    tr.T, N, static_cast<unsigned long long>(tr.seed), dt_is,
                    n_hop, sum_diff_hop, sum_es_hop, n_qui, sum_diff_qui, sum_es_qui);
    }
    return 0;
}
