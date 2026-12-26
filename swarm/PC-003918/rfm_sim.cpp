// Fast exact 2D alternating-diamond Random Fuse Network (RFN) creep simulator.
// Uses exact Fourier-space Green's function G0 + incremental rank-1 SPD inverse update
// (A_k^{-1} = A_{k-1}^{-1} + w_k w_k^T) with exact bridge/floating-island detection
// and periodic residual verification. Single-threaded deterministic RNG (splitmix64/xoshiro256**).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <vector>

#ifdef USE_CBLAS
#include <cblas.h>
#endif

static constexpr double PI = 3.14159265358979323846;

// Fast deterministic RNG: xoshiro256**
struct RNG {
    uint64_t s[4];
    static uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    }
    static inline uint64_t rotl(uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double uniform_pos() {
        double u = uniform();
        while (u <= 0.0) u = uniform();
        return u;
    }
    inline double normal() {
        double u1 = uniform_pos();
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
    inline double exponential() {
        return -std::log(uniform_pos());
    }
};

struct Bond {
    int u, v;       // node indices in [0, L*(L+1)-1], u has row y, v has row y+1
    int iu, iv;     // interior indices in [0, N_int-1], or -1 if busbar node
    double x, y;    // midpoint coordinates (x periodic in [0, L))
    int layer;      // row y in [0, L-1]
    int dir;        // 0 or 1
};

struct DiamondLattice {
    int L;
    int N_nodes;
    int N_int;      // L * (L - 1)
    int N_bonds;    // 2 * L * L
    std::vector<Bond> bonds;
    std::vector<std::vector<std::pair<int,int>>> adj; // adj[node] = {(neighbor, bond_idx)}
    std::vector<int> top_bonds;
    // Exact Green's function: G0[dx * N_int_y * N_int_y?], actually store
    // G0_tab[(y1 * N_y + y2) * L + dx] for y1,y2 in [0, L-2], dx in [0, L-1]
    // where dx = (x1 - x2 + L) % L, and y1,y2 are 0-based interior rows (actual row y+1).
    int N_y;
    std::vector<double> G0;

    explicit DiamondLattice(int L_) : L(L_), N_nodes(L_ * (L_ + 1)), N_int(L_ * (L_ - 1)), N_bonds(2 * L_ * L_), N_y(L_ - 1) {
        bonds.reserve(N_bonds);
        adj.resize(N_nodes);
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int u = y * L + x;
                int x1 = x;
                int x2 = (y % 2 == 0) ? ((x + 1) % L) : ((x + L - 1) % L);
                int v1 = (y + 1) * L + x1;
                int v2 = (y + 1) * L + x2;
                double ux = x + (y % 2 == 1 ? 0.5 : 0.0);
                double vx1 = x1 + ((y + 1) % 2 == 1 ? 0.5 : 0.0);
                double vx2 = x2 + ((y + 1) % 2 == 1 ? 0.5 : 0.0);
                // Minimal periodic shift for midpoint
                auto midx = [&](double a, double b) {
                    double d = b - a;
                    if (d > L * 0.5) d -= L;
                    if (d < -L * 0.5) d += L;
                    double m = a + 0.5 * d;
                    while (m < 0) m += L;
                    while (m >= L) m -= L;
                    return m;
                };
                int vs[2] = {v1, v2};
                double vxs[2] = {vx1, vx2};
                for (int d = 0; d < 2; ++d) {
                    int bidx = (int)bonds.size();
                    Bond b;
                    b.u = u;
                    b.v = vs[d];
                    b.iu = (y >= 1 && y <= L - 1) ? ((y - 1) * L + x) : -1;
                    b.iv = (y + 1 >= 1 && y + 1 <= L - 1) ? (y * L + (vs[d] % L)) : -1;
                    b.x = midx(ux, vxs[d]);
                    b.y = y + 0.5;
                    b.layer = y;
                    b.dir = d;
                    bonds.push_back(b);
                    adj[u].push_back({vs[d], bidx});
                    adj[vs[d]].push_back({u, bidx});
                    if (y == L - 1) top_bonds.push_back(bidx);
                }
            }
        }
        build_G0();
    }

    inline double g0(int iu, int iv) const {
        if (iu < 0 || iv < 0) return 0.0;
        int y1 = iu / L, x1 = iu - y1 * L;
        int y2 = iv / L, x2 = iv - y2 * L;
        int dx = x1 - x2;
        if (dx < 0) dx += L;
        return G0[(y1 * N_y + y2) * L + dx];
    }

    void build_G0() {
        // Fourier modes in x:
        // For even row r (actual y = r+1): neighbors at r+1 have x' in {x, x+1} if y even, {x, x-1} if y odd.
        // Gauge: psi(y, x) = phi(y) * exp(i * 2*pi*q*x / L), with phi(y) = exp(-i*pi*q/L) for odd y, 1 for even y.
        // Then coupling between row y and y+1 is symmetric: -s_q = -2*cos(pi*q/L).
        // Real-space Green's function:
        // G0((y1,x1),(y2,x2)) = (1/L) sum_{q=0}^{L-1} M_q^{-1}[y1,y2] * (phi_q(y1) conj(phi_q(y2))) * exp(i*2*pi*q*(x1-x2)/L)
        // Note: if y1 even, y2 odd -> phase factor = exp(+i*pi*q/L) * exp(i*2*pi*q*dx/L) = exp(i*2*pi*q*(dx+0.5)/L).
        //       if y1 odd, y2 even -> exp(-i*pi*q/L) * exp(i*2*pi*q*dx/L) = exp(i*2*pi*q*(dx-0.5)/L).
        // Check: for y1 odd (actual y1+1), coupling to even y2=y1+1 goes to x2=x1 and x2=x1-1,
        // so midpoint displacement is -0.5! Matches!
        G0.assign((size_t)N_y * N_y * L, 0.0);
        std::vector<double> M_inv((size_t)N_y * N_y);
        std::vector<double> c_prime(N_y), d_prime(N_y), diag(N_y, 4.0);

        for (int q = 0; q < L; ++q) {
            double s = 2.0 * std::cos(PI * q / L);
            // Note: for q=0, s=2 -> tridiag(4, -2, -2) is SPD (Dirichlet boundaries).
            // Wait: at q = L/2, s=0 -> diagonal matrix 4*I.
            // Invert tridiagonal matrix via Thomas algorithm for each rhs e_j
            for (int j = 0; j < N_y; ++j) {
                double off = -s;
                c_prime[0] = (N_y > 1) ? (off / 4.0) : 0.0;
                d_prime[0] = (j == 0 ? 1.0 : 0.0) / 4.0;
                for (int i = 1; i < N_y; ++i) {
                    double denom = 4.0 - off * c_prime[i - 1];
                    c_prime[i] = (i < N_y - 1) ? (off / denom) : 0.0;
                    d_prime[i] = ((i == j ? 1.0 : 0.0) - off * d_prime[i - 1]) / denom;
                }
                M_inv[(N_y - 1) * N_y + j] = d_prime[N_y - 1];
                for (int i = N_y - 2; i >= 0; --i) {
                    M_inv[i * N_y + j] = d_prime[i] - c_prime[i] * M_inv[(i + 1) * N_y + j];
                }
            }
            // Accumulate inverse DFT (take real part; imaginary parts cancel between q and L-q, wait check q=L/2?
            // At q=L/2, s=0 so M_inv is diagonal => y1==y2 => same parity => phase is 1, real!)
            // Wait: careful with symmetry of q and L-q for odd-even parity!
            // exp(i * pi * q / L) for q and q' = L-q:
            // cos(pi*(L-q)/L) = -cos(pi*q/L), wait!
            // For q' = L-q, s_{q'} = -s_q!
            // So M_{q'}^{-1}[y1, y2] = (-1)^{y1 - y2} M_q^{-1}[y1, y2]!
            // And phi_{q'}(y1) conj(phi_{q'}(y2)):
            //   if y1 even, y2 odd: exp(+i*pi*(L-q)/L) = -exp(-i*pi*q/L) = -conj(exp(+i*pi*q/L)).
            // Product (-1) * (-conj) = +conj!
            // So taking Re(...) of each q term IS exact!
            for (int y1 = 0; y1 < N_y; ++y1) {
                int ay1 = y1 + 1;
                for (int y2 = 0; y2 < N_y; ++y2) {
                    int ay2 = y2 + 1;
                    double mval = M_inv[y1 * N_y + y2] / L;
                    if (std::abs(mval) == 0.0) continue;
                    double pshift = 0.0;
                    if ((ay1 & 1) == 0 && (ay2 & 1) == 1) pshift = +0.5;
                    else if ((ay1 & 1) == 1 && (ay2 & 1) == 0) pshift = -0.5;
                    double* dst = &G0[(y1 * N_y + y2) * L];
                    for (int dx = 0; dx < L; ++dx) {
                        double ang = 2.0 * PI * q * (dx + pshift) / L;
                        dst[dx] += mval * std::cos(ang);
                    }
                }
            }
        }
    }

    // Verify A0 * G0 = I on random columns
    double verify_G0() const {
        double max_err = 0.0;
        for (int test = 0; test < std::min(N_int, 8); ++test) {
            int j = (test * 37) % N_int;
            for (int i = 0; i < N_int; ++i) {
                int y = i / L + 1, x = i % L;
                int node = y * L + x;
                double lhs = 4.0 * g0(i, j);
                for (auto& nb : adj[node]) {
                    int ny = nb.first / L, nx = nb.first % L;
                    if (ny >= 1 && ny <= L - 1) {
                        lhs -= g0((ny - 1) * L + nx, j);
                    }
                }
                double rhs = (i == j) ? 1.0 : 0.0;
                max_err = std::max(max_err, std::abs(lhs - rhs));
            }
        }
        return max_err;
    }
};

// Incremental exact solver maintaining A_k^{-1} = A_0^{-1} + sum_{j=0}^{k-1} w_j w_j^T
struct IncrementalSolver {
    const DiamondLattice& lat;
    int N_int;
    int max_rank;
    int rank;
    // Column-major matrix W of size N_int x max_rank (actually store row-major? No, col-major for dgemv!)
    std::vector<double> W;
    std::vector<double> v;          // interior node voltages for V_bot=0, V_top=1
    std::vector<double> v_full;     // all node voltages
    std::vector<double> u0_buf;
    std::vector<double> c_buf;
    std::vector<double> uk_buf;
    std::vector<uint8_t> broken;    // 1 if fuse burned
    std::vector<uint8_t> in_A;      // 1 if removed from matrix A
    std::vector<uint8_t> dead_island; // 1 if bond carries strictly 0 current forever (in busbar-free island)
    std::vector<int> bfs_vis;
    std::vector<int> bfs_q;
    double G;                       // macroscopic conductance (current for V_top=1)
    bool failed;
    int n_skipped_bridges;
    int bfs_stamp;

    explicit IncrementalSolver(const DiamondLattice& lat_, int max_r = 256)
        : lat(lat_), N_int(lat_.N_int), max_rank(max_r), rank(0),
          W((size_t)N_int * max_r), v(N_int), v_full(lat_.N_nodes),
          u0_buf(N_int), c_buf(max_r), uk_buf(N_int),
          broken(lat_.N_bonds, 0), in_A(lat_.N_bonds, 0), dead_island(lat_.N_bonds, 0),
          bfs_vis(lat_.N_nodes, 0), bfs_q(lat_.N_nodes), G(0.0), failed(false),
          n_skipped_bridges(0), bfs_stamp(0) {
        reset();
    }

    void reset() {
        rank = 0;
        std::fill(broken.begin(), broken.end(), 0);
        std::fill(in_A.begin(), in_A.end(), 0);
        std::fill(dead_island.begin(), dead_island.end(), 0);
        failed = false;
        n_skipped_bridges = 0;
        int L = lat.L;
        for (int y = 0; y <= L; ++y) {
            double vy = (double)y / L;
            for (int x = 0; x < L; ++x) {
                v_full[y * L + x] = vy;
                if (y >= 1 && y <= L - 1) v[(y - 1) * L + x] = vy;
            }
        }
        G = 2.0; // 2L bonds of drop 1/L => total current 2.0
    }

    void ensure_capacity(int needed) {
        if (needed <= max_rank) return;
        int new_cap = std::max(max_rank * 2, needed);
        W.resize((size_t)N_int * new_cap);
        c_buf.resize(new_cap);
        max_rank = new_cap;
    }

    // BFS check whether bottom busbar (y=0) and top busbar (y=L) are still connected
    // via unbroken bonds.
    bool check_percolates() {
        int L = lat.L;
        ++bfs_stamp;
        int qh = 0, qt = 0;
        for (int x = 0; x < L; ++x) {
            int node = x; // y=0
            bfs_vis[node] = bfs_stamp;
            bfs_q[qt++] = node;
        }
        while (qh < qt) {
            int cur = bfs_q[qh++];
            for (auto& nb : lat.adj[cur]) {
                if (broken[nb.second]) continue;
                int nxt = nb.first;
                if (nxt >= L * L) return true; // reached top busbar
                if (bfs_vis[nxt] != bfs_stamp) {
                    bfs_vis[nxt] = bfs_stamp;
                    bfs_q[qt++] = nxt;
                }
            }
        }
        return false;
    }

    // After skipping a bridge bond b that carries ~0 current, mark any component
    // unreachable from both busbars (without crossing broken bonds or b) as dead_island.
    void mark_dead_islands() {
        int L = lat.L;
        ++bfs_stamp;
        int qh = 0, qt = 0;
        for (int x = 0; x < L; ++x) {
            int nb0 = x;
            int nb1 = L * L + x;
            bfs_vis[nb0] = bfs_stamp;
            bfs_q[qt++] = nb0;
            bfs_vis[nb1] = bfs_stamp;
            bfs_q[qt++] = nb1;
        }
        while (qh < qt) {
            int cur = bfs_q[qh++];
            for (auto& nb : lat.adj[cur]) {
                if (broken[nb.second]) continue;
                int nxt = nb.first;
                if (bfs_vis[nxt] != bfs_stamp) {
                    bfs_vis[nxt] = bfs_stamp;
                    bfs_q[qt++] = nxt;
                }
            }
        }
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (!broken[b] && !dead_island[b]) {
                if (bfs_vis[lat.bonds[b].u] != bfs_stamp || bfs_vis[lat.bonds[b].v] != bfs_stamp) {
                    dead_island[b] = 1;
                }
            }
        }
    }

    void update_G_and_vfull() {
        int L = lat.L;
        for (int i = 0; i < N_int; ++i) {
            v_full[L + i] = v[i];
        }
        double gsum = 0.0;
        for (int b : lat.top_bonds) {
            if (!broken[b]) {
                gsum += (1.0 - v_full[lat.bonds[b].u]);
            }
        }
        G = gsum;
        if (G <= 1e-10) {
            failed = true;
        }
    }

    // Remove a bond bidx. Returns false if macroscopic failure occurs.
    bool break_bond(int bidx) {
        if (broken[bidx]) return !failed;
        broken[bidx] = 1;
        if (dead_island[bidx]) {
            return !failed;
        }
        const Bond& b = lat.bonds[bidx];
        int iu = b.iu, iv = b.iv;
        if (iu < 0 && iv < 0) return !failed;

        // Compute u0 = A0^{-1} b_k
        // where b_k = e_iu - e_iv (with e_{-1} = 0)
        int L = lat.L;
        int N_y = lat.N_y;
        int xu = (iu >= 0) ? (iu % L) : 0;
        int xv = (iv >= 0) ? (iv % L) : 0;

        if (iu >= 0 && iv >= 0) {
            // Careful: G0[(y1*N_y + y2)*L + dx] where dx = (x1 - x2 + L) % L
            // Since G0 is symmetric: g0(i, iu) = g0(iu, i) = G0[(yu*N_y + yi)*L + (xu - xi + L)%L]
            int yu = iu / L, yv = iv / L;
            for (int yi = 0; yi < N_y; ++yi) {
                const double* pu = &lat.G0[(yu * N_y + yi) * L];
                const double* pv = &lat.G0[(yv * N_y + yi) * L];
                double* dst = &u0_buf[yi * L];
                for (int xi = 0; xi < L; ++xi) {
                    int dxu = xu - xi; if (dxu < 0) dxu += L;
                    int dxv = xv - xi; if (dxv < 0) dxv += L;
                    dst[xi] = pu[dxu] - pv[dxv];
                }
            }
        } else if (iu >= 0) {
            int yu = iu / L;
            for (int yi = 0; yi < N_y; ++yi) {
                const double* pu = &lat.G0[(yu * N_y + yi) * L];
                double* dst = &u0_buf[yi * L];
                for (int xi = 0; xi < L; ++xi) {
                    int dxu = xu - xi; if (dxu < 0) dxu += L;
                    dst[xi] = pu[dxu];
                }
            }
        } else {
            int yv = iv / L;
            for (int yi = 0; yi < N_y; ++yi) {
                const double* pv = &lat.G0[(yv * N_y + yi) * L];
                double* dst = &u0_buf[yi * L];
                for (int xi = 0; xi < L; ++xi) {
                    int dxv = xv - xi; if (dxv < 0) dxv += L;
                    dst[xi] = -pv[dxv];
                }
            }
        }

        double b_u0 = (iu >= 0 ? u0_buf[iu] : 0.0) - (iv >= 0 ? u0_buf[iv] : 0.0);
        double sum_c2 = 0.0;
        for (int j = 0; j < rank; ++j) {
            const double* wj = &W[(size_t)j * N_int];
            double cj = (iu >= 0 ? wj[iu] : 0.0) - (iv >= 0 ? wj[iv] : 0.0);
            c_buf[j] = cj;
            sum_c2 += cj * cj;
        }
        double p = 1.0 - b_u0 - sum_c2;

        if (p <= 1e-7) {
            // Check topological connectivity first!
            if (!check_percolates()) {
                G = 0.0;
                failed = true;
                return false;
            }
            // If still percolating, check if it's a true bridge to a floating island
            // (or near-zero pivot due to numerical drift when G is tiny).
            // Verify bond voltage drop:
            double dv = v_full[b.v] - v_full[b.u];
            if (std::abs(dv) > 1e-4) {
                // Might be nearly critical thin neck (true small p) -> check residual / keep if positive
                if (p <= 1e-10) {
                    // Check exact residual isn't corrupted; mark failed only if disconnected
                    // Actually a real thin neck has p >= 1/L^2 ~ 1e-4! So p <= 1e-7 with |dv| > 1e-4
                    // can only happen if rounding error hit or G is essentially 0.
                    double res = compute_residual();
                    if (res > 1e-6 || G < 1e-5) {
                        std::cerr << "WARNING: small pivot p=" << p << " dv=" << dv << " G=" << G << " res=" << res << "\n";
                    }
                }
            }
            // Skip adding this bridge to A; mark newly disconnected island bonds dead.
            ++n_skipped_bridges;
            mark_dead_islands();
            update_G_and_vfull();
            return !failed;
        }

        // uk = u0 + W * c
        std::memcpy(uk_buf.data(), u0_buf.data(), N_int * sizeof(double));
        if (rank > 0) {
#ifdef USE_CBLAS
            cblas_dgemv(CblasColMajor, CblasNoTrans, N_int, rank, 1.0, W.data(), N_int, c_buf.data(), 1, 1.0, uk_buf.data(), 1);
#else
            for (int j = 0; j < rank; ++j) {
                double cj = c_buf[j];
                if (cj == 0.0) continue;
                const double* wj = &W[(size_t)j * N_int];
                for (int i = 0; i < N_int; ++i) uk_buf[i] += cj * wj[i];
            }
#endif
        }
        double inv_sqrt_p = 1.0 / std::sqrt(p);
        ensure_capacity(rank + 1);
        double* wk = &W[(size_t)rank * N_int];
        for (int i = 0; i < N_int; ++i) wk[i] = uk_buf[i] * inv_sqrt_p;

        double bv = v_full[b.u] - v_full[b.v];
        double alpha = bv * inv_sqrt_p;
        for (int i = 0; i < N_int; ++i) v[i] += alpha * wk[i];
        ++rank;
        in_A[bidx] = 1;
        update_G_and_vfull();
        return !failed;
    }

    inline double unit_bond_current(int bidx) const {
        if (broken[bidx] || dead_island[bidx]) return 0.0;
        const Bond& b = lat.bonds[bidx];
        return v_full[b.v] - v_full[b.u];
    }

    // Check max |A_m v - f| over interior nodes (exact check on matrix in_A)
    double compute_residual() const {
        int L = lat.L;
        double max_res = 0.0;
        for (int i = 0; i < N_int; ++i) {
            int y = i / L + 1, x = i % L;
            int node = y * L + x;
            double sum = 0.0;
            for (auto& nb : lat.adj[node]) {
                if (in_A[nb.second]) continue;
                sum += (v_full[node] - v_full[nb.first]);
            }
            max_res = std::max(max_res, std::abs(sum));
        }
        return max_res;
    }
};

// Direct banded/dense Cholesky solve of A_m v = f for selftest verification.
std::vector<double> direct_solve(const DiamondLattice& lat, const std::vector<uint8_t>& broken) {
    int n = lat.N_int;
    int L = lat.L;
    std::vector<double> A((size_t)n * n, 0.0), rhs(n, 0.0);
    for (int bidx = 0; bidx < lat.N_bonds; ++bidx) {
        if (broken[bidx]) continue;
        const Bond& b = lat.bonds[bidx];
        if (b.iu >= 0 && b.iv >= 0) {
            A[(size_t)b.iu * n + b.iu] += 1.0;
            A[(size_t)b.iv * n + b.iv] += 1.0;
            A[(size_t)b.iu * n + b.iv] -= 1.0;
            A[(size_t)b.iv * n + b.iu] -= 1.0;
        } else if (b.iu >= 0) {
            A[(size_t)b.iu * n + b.iu] += 1.0;
            if (b.v >= L * L) rhs[b.iu] += 1.0;
        } else if (b.iv >= 0) {
            A[(size_t)b.iv * n + b.iv] += 1.0;
            if (b.v >= L * L) rhs[b.iv] += 1.0;
        }
    }
    // Regularize completely disconnected interior nodes slightly so Cholesky succeeds
    for (int i = 0; i < n; ++i) {
        if (A[(size_t)i * n + i] == 0.0) A[(size_t)i * n + i] = 1.0;
    }
    // Simple Cholesky (only used in selftest at small L)
    std::vector<double> low((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = A[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) s -= low[(size_t)i * n + k] * low[(size_t)j * n + k];
            if (i == j) low[(size_t)i * n + j] = (s > 1e-12) ? std::sqrt(s) : 1e-6;
            else low[(size_t)i * n + j] = s / low[(size_t)j * n + j];
        }
    }
    std::vector<double> y(n), x(n);
    for (int i = 0; i < n; ++i) {
        double s = rhs[i];
        for (int k = 0; k < i; ++k) s -= low[(size_t)i * n + k] * y[k];
        y[i] = s / low[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = y[i];
        for (int k = i + 1; k < n; ++k) s -= low[(size_t)k * n + i] * x[k];
        x[i] = s / low[(size_t)i * n + i];
    }
    return x;
}

double draw_threshold(RNG& rng, const std::string& dist, double k, double scale) {
    if (dist == "weibull") {
        // Mean of Weibull(k, theta0) is theta0 * Gamma(1 + 1/k) = 1 when theta0 = 1/Gamma(1+1/k)
        double theta0 = scale / std::tgamma(1.0 + 1.0 / k);
        return theta0 * std::pow(rng.exponential(), 1.0 / k);
    } else if (dist == "uniform") {
        // Uniform on [0, 2*scale] (mean = scale)
        return 2.0 * scale * rng.uniform_pos();
    } else if (dist == "powerlaw") {
        // CDF F(theta) = (theta / (2*scale))^k on [0, 2*scale]; mean = 2*scale*k/(k+1) -> normalize mean=scale
        double u = rng.uniform_pos();
        double tmax = scale * (k + 1.0) / k;
        return tmax * std::pow(u, 1.0 / k);
    } else if (dist == "lognormal") {
        // sigma = k, mean = scale
        double sigma = k;
        double mu = std::log(scale) - 0.5 * sigma * sigma;
        return std::exp(mu + sigma * rng.normal());
    }
    std::cerr << "Unknown dist: " << dist << "\n";
    std::exit(1);
}

// Compute quasistatic peak current I_p (extremal T=0 loading)
double compute_Ip(IncrementalSolver& sol, const std::vector<double>& thresh, bool* ok = nullptr, int* n_broken_at_peak = nullptr) {
    sol.reset();
    const DiamondLattice& lat = sol.lat;
    double I_max = 0.0;
    int broken_cnt = 0;
    int broken_peak = 0;
    while (!sol.failed) {
        // Find minimum ratio theta_e / |I_unit_e| among surviving non-dead bonds
        double min_I = std::numeric_limits<double>::infinity();
        int best_b = -1;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            double iu = std::abs(sol.unit_bond_current(b));
            if (iu <= 1e-14) continue;
            double I_break = thresh[b] * sol.G / iu;
            if (I_break < min_I) {
                min_I = I_break;
                best_b = b;
            }
        }
        if (best_b < 0) break;
        if (min_I > I_max) {
            I_max = min_I;
            broken_peak = broken_cnt;
        }
        sol.break_bond(best_b);
        ++broken_cnt;
    }
    if (ok) *ok = true;
    if (n_broken_at_peak) *n_broken_at_peak = broken_peak;
    return I_max;
}

// Avalanche relaxation at fixed current I_load; returns number of bonds broken in this athermal cascade
// (excluding the triggering bond). Also optionally appends broken bond indices to out_bonds.
int relax_avalanche(IncrementalSolver& sol, const std::vector<double>& thresh, double I_load,
                    std::vector<int>* out_bonds = nullptr, std::vector<int>* wave_buf = nullptr) {
    const DiamondLattice& lat = sol.lat;
    std::vector<int> local_wave;
    std::vector<int>& wave = wave_buf ? *wave_buf : local_wave;
    int extra = 0;
    while (!sol.failed) {
        wave.clear();
        double scale = I_load / sol.G;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            double cur = std::abs(sol.unit_bond_current(b)) * scale;
            if (cur >= thresh[b]) {
                wave.push_back(b);
            }
        }
        if (wave.empty()) break;
        for (int b : wave) {
            if (!sol.broken[b]) {
                sol.break_bond(b);
                ++extra;
                if (out_bonds) out_bonds->push_back(b);
                if (sol.failed) break;
            }
        }
    }
    return extra;
}

// Run one creep simulation and optionally dump per-event log.
struct CreepSummary {
    uint64_t seed;
    double Ip;
    double I_load;
    double scale_shift;
    bool immediate_fail;
    int n_init_broken;
    int n_thermal;
    int n_total_broken;
    double t_fail;
    double max_res;
    std::vector<int> aval_sizes;       // excludes final catastrophic avalanche
    int final_aval_size;
    // Per-thermal-event records if requested
    std::vector<double> ev_t;
    std::vector<double> ev_dt;
    std::vector<double> ev_G;
    std::vector<int> ev_s;
    std::vector<int> ev_nbrok;
    std::vector<int> ev_trig_bond;
    std::vector<int> ev_n_dead_island;
    std::vector<uint8_t> ev_trig_in_island;
    // All broken bond indices in exact chronological order, with ev_id (-1 for t=0 init)
    std::vector<int> broken_order;
    std::vector<int> broken_ev_id;
};

CreepSummary run_creep(IncrementalSolver& sol, uint64_t seed, const std::string& dist, double k,
                       double eta_std, double I_load, double T, bool use_sample_Ip, double I_frac,
                       bool record_full, double t_max = 1e300, int max_events = 200000) {
    RNG rng(seed);
    const DiamondLattice& lat = sol.lat;
    CreepSummary res;
    res.seed = seed;
    res.scale_shift = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
    if (res.scale_shift < 0.2) res.scale_shift = 0.2;

    std::vector<double> thresh(lat.N_bonds);
    for (int b = 0; b < lat.N_bonds; ++b) {
        thresh[b] = draw_threshold(rng, dist, k, res.scale_shift);
    }

    // Compute exact sample Ip first (doesn't touch RNG)
    res.Ip = compute_Ip(sol, thresh);
    res.I_load = use_sample_Ip ? (I_frac * res.Ip) : I_load;

    sol.reset();
    res.immediate_fail = false;
    res.n_init_broken = 0;
    res.n_thermal = 0;
    res.n_total_broken = 0;
    res.t_fail = 0.0;
    res.final_aval_size = 0;
    res.max_res = 0.0;

    std::vector<int> wave_buf, aval_bonds;
    // Initial t=0 athermal overloading
    int init_extra = relax_avalanche(sol, thresh, res.I_load, record_full ? &aval_bonds : nullptr, &wave_buf);
    res.n_init_broken = init_extra;
    res.n_total_broken = init_extra;
    if (record_full) {
        for (int b : aval_bonds) {
            res.broken_order.push_back(b);
            res.broken_ev_id.push_back(-1);
        }
    }
    if (sol.failed) {
        res.immediate_fail = true;
        res.final_aval_size = init_extra;
        return res;
    }

    double t = 0.0;
    std::vector<double> log_rates(lat.N_bonds);
    std::vector<double> rates(lat.N_bonds);

    for (int ev = 0; ev < max_events && !sol.failed; ++ev) {
        double scale = res.I_load / sol.G;
        // Shift by max log rate to prevent underflow/overflow at low T!
        double max_lr = -std::numeric_limits<double>::infinity();
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) continue;
            double cur = sol.dead_island[b] ? 0.0 : (std::abs(sol.unit_bond_current(b)) * scale);
            double lr = -(thresh[b] - cur) / T;
            log_rates[b] = lr;
            if (lr > max_lr) max_lr = lr;
        }
        if (!std::isfinite(max_lr)) break;
        double sum_w = 0.0;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) { rates[b] = 0.0; continue; }
            double w = std::exp(log_rates[b] - max_lr);
            rates[b] = w;
            sum_w += w;
        }
        // dt = Exp(1) / (sum_w * exp(max_lr)) -> log(dt) = log(Exp(1)) - log(sum_w) - max_lr
        // Wait: if max_lr is very negative (huge lifetimes), keep track directly; cap overflow gently
        double log_dt = std::log(rng.exponential()) - std::log(sum_w) - max_lr;
        double dt = (log_dt > 700.0) ? 1e304 : std::exp(log_dt);
        if (t + dt > t_max) {
            res.t_fail = t_max;
            break;
        }
        t += dt;

        // Sample failing bond proportional to rates[b]
        double target = rng.uniform() * sum_w;
        double cum = 0.0;
        int chosen = -1;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) continue;
            cum += rates[b];
            if (cum >= target) { chosen = b; break; }
        }
        if (chosen < 0) {
            for (int b = lat.N_bonds - 1; b >= 0; --b) {
                if (!sol.broken[b]) { chosen = b; break; }
            }
        }
        uint8_t trig_isl = sol.dead_island[chosen];
        sol.break_bond(chosen);
        int extra = 0;
        aval_bonds.clear();
        if (!sol.failed) {
            extra = relax_avalanche(sol, thresh, res.I_load, record_full ? &aval_bonds : nullptr, &wave_buf);
        }
        int s = 1 + extra;
        ++res.n_thermal;
        res.n_total_broken += s;

        if (record_full) {
            res.ev_t.push_back(t);
            res.ev_dt.push_back(dt);
            res.ev_G.push_back(sol.G);
            res.ev_s.push_back(s);
            res.ev_nbrok.push_back(res.n_total_broken);
            res.ev_trig_bond.push_back(chosen);
            res.ev_trig_in_island.push_back(trig_isl);
            res.broken_order.push_back(chosen);
            res.broken_ev_id.push_back(ev);
            for (int b : aval_bonds) {
                res.broken_order.push_back(b);
                res.broken_ev_id.push_back(ev);
            }
        }
        if (sol.failed) {
            res.t_fail = t;
            res.final_aval_size = s;
            break;
        } else {
            res.aval_sizes.push_back(s);
        }
    }
    res.max_res = sol.compute_residual();
    return res;
}

int run_selftest() {
    std::cout << "Running selftest...\n";
    for (int L : {6, 8, 12}) {
        DiamondLattice lat(L);
        double gerr = lat.verify_G0();
        std::cout << "L=" << L << " G0 max |A0 G0 - I| = " << gerr << "\n";
        if (gerr > 1e-12) return 1;

        IncrementalSolver sol(lat);
        RNG rng(12345 + L);
        std::vector<double> thresh(lat.N_bonds);
        for (int b = 0; b < lat.N_bonds; ++b) thresh[b] = draw_threshold(rng, "weibull", 2.0, 1.0);

        double max_verr = 0.0;
        double max_ierr = 0.0;
        double max_res = 0.0;
        int steps = 0;
        while (!sol.failed && steps < lat.N_bonds) {
            // Pick highest current bond to force cracks/bridges quickly!
            int best = -1;
            double best_r = 1e100;
            for (int b = 0; b < lat.N_bonds; ++b) {
                if (sol.broken[b] || sol.dead_island[b]) continue;
                double iu = std::abs(sol.unit_bond_current(b));
                if (iu < 1e-12) continue;
                double r = thresh[b] / iu;
                if (r < best_r) { best_r = r; best = b; }
            }
            if (best < 0) break;
            sol.break_bond(best);
            ++steps;
            if (sol.failed) break;
            max_res = std::max(max_res, sol.compute_residual());
            // Compare every 5 steps (and last steps) against direct Cholesky
            if (L <= 12 && (steps % 3 == 0 || sol.G < 0.5)) {
                auto vd = direct_solve(lat, sol.broken);
                for (int b = 0; b < lat.N_bonds; ++b) {
                    if (sol.broken[b] || sol.dead_island[b]) continue;
                    const Bond& bd = lat.bonds[b];
                    double vu_d = (bd.iu >= 0) ? vd[bd.iu] : 0.0;
                    double vv_d = (bd.iv >= 0) ? vd[bd.iv] : (bd.v >= L * L ? 1.0 : 0.0);
                    double id = vv_d - vu_d;
                    double ic = sol.unit_bond_current(b);
                    max_ierr = std::max(max_ierr, std::abs(id - ic));
                }
                for (int i = 0; i < lat.N_int; ++i) {
                    // Skip nodes in dead islands (their voltage is undefined in direct_solve)
                    int node = i + L;
                    bool on_dead = true;
                    for (auto& nb : lat.adj[node]) if (!sol.broken[nb.second] && !sol.dead_island[nb.second]) { on_dead = false; break; }
                    if (!on_dead) max_verr = std::max(max_verr, std::abs(vd[i] - sol.v[i]));
                }
            }
        }
        std::cout << "L=" << L << " steps=" << steps << " skipped_bridges=" << sol.n_skipped_bridges
                  << " max_res=" << max_res << " max_verr=" << max_verr << " max_ierr=" << max_ierr << "\n";
        if (max_ierr > 1e-8 || max_res > 1e-8) return 2;
    }
    std::cout << "SELFTEST PASSED!\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        return run_selftest();
    }

    // Parse CLI options
    std::string mode = "pilot"; // "pilot", "ip", "dump"
    std::string model = "rfn";  // "rfn" or "dfbm"
    int L = 32;
    std::string dist = "weibull";
    double k = 2.0;
    double eta_std = 0.0;
    double T = 0.03;
    double I_frac = 0.7;
    double I_load = -1.0; // if >0, fixed load; else I_frac * mean_Ip or sample_Ip
    int use_sample_Ip = 0;
    int n_samples = 100;
    int n_cal = 200;
    uint64_t seed0 = 1000;
    std::string out_prefix = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() { if (i + 1 >= argc) { std::cerr << "Missing arg for " << a << "\n"; std::exit(1); } return std::string(argv[++i]); };
        if (a == "--mode") mode = need();
        else if (a == "--model") model = need();
        else if (a == "--L") L = std::stoi(need());
        else if (a == "--dist") dist = need();
        else if (a == "--k") k = std::stod(need());
        else if (a == "--eta") eta_std = std::stod(need());
        else if (a == "--T") T = std::stod(need());
        else if (a == "--ifrac") I_frac = std::stod(need());
        else if (a == "--iload") I_load = std::stod(need());
        else if (a == "--sample-ip") use_sample_Ip = std::stoi(need());
        else if (a == "--n") n_samples = std::stoi(need());
        else if (a == "--ncal") n_cal = std::stoi(need());
        else if (a == "--seed") seed0 = std::stoull(need());
        else if (a == "--out") out_prefix = need();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    if (model == "dfbm") {
        // Exact equal-load-sharing Democratic Fiber Bundle Model (N = 2*L*L fibers, matching RFN bond count)
        // Each surviving fiber carries equal force f = F / n_alive.
        // Same threshold distribution, same KMC Arrhenius rate exp(-(theta - f)/T), same avalanche rule!
        // Note: scale F so f = I_load / n_alive, where F_peak = max_m (N - m) * theta_{(m)}.
        int N = 2 * L * L;
        auto dfbm_Ip = [&](std::vector<double> th) {
            std::sort(th.begin(), th.end());
            double mx = 0.0;
            for (int i = 0; i < N; ++i) mx = std::max(mx, (double)(N - i) * th[i]);
            return mx;
        };
        if (I_load < 0.0 && !use_sample_Ip) {
            double sum = 0.0;
            for (int s = 0; s < n_cal; ++s) {
                RNG rng(900000000ULL + (uint64_t)L * 100000ULL + s);
                double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
                if (sc < 0.2) sc = 0.2;
                std::vector<double> th(N);
                for (int b = 0; b < N; ++b) th[b] = draw_threshold(rng, dist, k, sc);
                sum += dfbm_Ip(th);
            }
            I_load = I_frac * (sum / n_cal);
        }
        std::ofstream fm, fe, fb;
        if (mode == "dump") {
            fm.open(out_prefix + "_meta.csv");
            fm << "sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,ev_count,brok_offset,brok_count\n";
            fm << std::setprecision(15);
            fe.open(out_prefix + "_events.bin", std::ios::binary);
            fb.open(out_prefix + "_broken.bin", std::ios::binary);
        }
        struct EvRec { double t, dt, G; int32_t s, nbrok, trig_bond; int32_t trig_isl; };
        struct BrRec { int32_t bond_id, ev_id; };
        uint64_t ev_off = 0, br_off = 0;
        int imm = 0;
        std::vector<int> all_s;
        double sum_nth = 0.0, sum_nb = 0.0;
        for (int s = 0; s < n_samples; ++s) {
            RNG rng(seed0 + s);
            double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
            if (sc < 0.2) sc = 0.2;
            std::vector<double> th(N);
            std::vector<uint8_t> br(N, 0);
            for (int b = 0; b < N; ++b) th[b] = draw_threshold(rng, dist, k, sc);
            double Ip = dfbm_Ip(th);
            double Fl = use_sample_Ip ? (I_frac * Ip) : I_load;
            int alive = N;
            auto relax = [&](std::vector<int>* out_b) {
                int ex = 0;
                while (alive > 0) {
                    double cur = Fl / alive;
                    int wave = 0;
                    for (int b = 0; b < N; ++b) {
                        if (!br[b] && th[b] <= cur) {
                            br[b] = 1; --alive; ++ex; ++wave;
                            if (out_b) out_b->push_back(b);
                        }
                    }
                    if (wave == 0) break;
                }
                return ex;
            };
            std::vector<int> ab, br_ord, br_ev;
            int n_init = relax(mode == "dump" ? &ab : nullptr);
            if (mode == "dump") for (int b : ab) { br_ord.push_back(b); br_ev.push_back(-1); }
            bool is_imm = (alive == 0);
            if (is_imm) ++imm;
            double t = 0.0;
            int nth = 0, ntot = n_init, final_s = is_imm ? n_init : 0;
            std::vector<EvRec> evs;
            std::vector<double> lr(N), rt(N);
            while (alive > 0) {
                double cur = Fl / alive;
                double mlr = -1e300;
                for (int b = 0; b < N; ++b) {
                    if (br[b]) continue;
                    double v = -(th[b] - cur) / T;
                    lr[b] = v; if (v > mlr) mlr = v;
                }
                double sw = 0.0;
                for (int b = 0; b < N; ++b) { if (!br[b]) { rt[b] = std::exp(lr[b] - mlr); sw += rt[b]; } }
                double ldt = std::log(rng.exponential()) - std::log(sw) - mlr;
                double dt = (ldt > 700.0) ? 1e304 : std::exp(ldt);
                t += dt;
                double tgt = rng.uniform() * sw, cum = 0.0;
                int ch = -1;
                for (int b = 0; b < N; ++b) { if (br[b]) continue; cum += rt[b]; if (cum >= tgt) { ch = b; break; } }
                if (ch < 0) for (int b = N - 1; b >= 0; --b) if (!br[b]) { ch = b; break; }
                br[ch] = 1; --alive;
                ab.clear();
                int ex = relax(mode == "dump" ? &ab : nullptr);
                int sz = 1 + ex;
                ++nth; ntot += sz;
                if (mode == "dump") {
                    evs.push_back(EvRec{t, dt, 2.0 * (double)alive / N, sz, ntot, ch, 0});
                    br_ord.push_back(ch); br_ev.push_back(nth - 1);
                    for (int b : ab) { br_ord.push_back(b); br_ev.push_back(nth - 1); }
                }
                if (alive == 0) { final_s = sz; break; }
                else if (mode == "pilot") all_s.push_back(sz);
            }
            if (!is_imm) { sum_nth += nth; sum_nb += ntot; }
            if (mode == "dump") {
                fm << s << "," << (seed0 + s) << "," << Ip << "," << Fl << "," << sc << ","
                   << (is_imm ? 1 : 0) << "," << n_init << "," << nth << "," << ntot << ","
                   << t << "," << final_s << ",0," << ev_off << "," << evs.size() << ","
                   << br_off << "," << br_ord.size() << "\n";
                fe.write(reinterpret_cast<const char*>(evs.data()), evs.size() * sizeof(EvRec));
                for (size_t i = 0; i < br_ord.size(); ++i) { BrRec r{br_ord[i], br_ev[i]}; fb.write(reinterpret_cast<const char*>(&r), sizeof(r)); }
                ev_off += evs.size(); br_off += br_ord.size();
            }
        }
        int ok = n_samples - imm;
        int smax = all_s.empty() ? 0 : *std::max_element(all_s.begin(), all_s.end());
        std::cout << "DFBM DONE: L=" << L << " N=" << N << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load << " ok=" << ok << "/" << n_samples
                  << " imm=" << imm << " nth=" << (ok ? sum_nth / ok : 0) << " nbrok=" << (ok ? sum_nb / ok : 0)
                  << " smax=" << smax << "\n";
        if (mode == "pilot" && !out_prefix.empty()) {
            std::ofstream fa(out_prefix + "_aval.bin", std::ios::binary);
            fa.write(reinterpret_cast<const char*>(all_s.data()), all_s.size() * sizeof(int32_t));
        }
        return 0;
    }

    DiamondLattice lat(L);
    IncrementalSolver sol(lat);

    if (mode == "ip") {
        double sum = 0.0, sum2 = 0.0, s_nb = 0.0;
        for (int s = 0; s < n_samples; ++s) {
            RNG rng(seed0 + s);
            double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
            if (sc < 0.2) sc = 0.2;
            std::vector<double> th(lat.N_bonds);
            for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_threshold(rng, dist, k, sc);
            int nb = 0;
            double ip = compute_Ip(sol, th, nullptr, &nb);
            sum += ip; sum2 += ip * ip; s_nb += nb;
        }
        double mean = sum / n_samples;
        double var = std::max(0.0, sum2 / n_samples - mean * mean);
        std::cout << std::setprecision(10) << "L=" << L << " dist=" << dist << " k=" << k
                  << " eta=" << eta_std << " n=" << n_samples
                  << " Ip_mean=" << mean << " Ip_std=" << std::sqrt(var)
                  << " Ip_over_L=" << mean / L << " nb_peak_mean=" << s_nb / n_samples << "\n";
        return 0;
    }

    // If I_load < 0 and not use_sample_Ip, calibrate mean Ip from fixed n_cal samples (independent seed offset)
    if (I_load < 0.0 && !use_sample_Ip) {
        double sum = 0.0;
        for (int s = 0; s < n_cal; ++s) {
            RNG rng(900000000ULL + (uint64_t)L * 100000ULL + s);
            double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
            if (sc < 0.2) sc = 0.2;
            std::vector<double> th(lat.N_bonds);
            for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_threshold(rng, dist, k, sc);
            sum += compute_Ip(sol, th);
        }
        I_load = I_frac * (sum / n_cal);
    }

    if (mode == "pilot") {
        int imm = 0;
        double sum_nth = 0.0, sum_nb = 0.0, sum_logtf = 0.0, sum_logtf2 = 0.0;
        double max_res = 0.0;
        std::vector<int> all_s;
        for (int s = 0; s < n_samples; ++s) {
            CreepSummary r = run_creep(sol, seed0 + s, dist, k, eta_std, I_load, T, use_sample_Ip != 0, I_frac, false);
            max_res = std::max(max_res, r.max_res);
            if (r.immediate_fail) { ++imm; continue; }
            sum_nth += r.n_thermal;
            sum_nb += r.n_total_broken;
            double ltf = std::log(std::max(1e-300, r.t_fail));
            sum_logtf += ltf;
            sum_logtf2 += ltf * ltf;
            all_s.insert(all_s.end(), r.aval_sizes.begin(), r.aval_sizes.end());
        }
        int ok = n_samples - imm;
        double mltf = ok > 0 ? sum_logtf / ok : 0.0;
        double sltf = ok > 0 ? std::sqrt(std::max(0.0, sum_logtf2 / ok - mltf * mltf)) : 0.0;
        int smax = all_s.empty() ? 0 : *std::max_element(all_s.begin(), all_s.end());
        int ngt1 = 0, ngt10 = 0;
        for (int x : all_s) { if (x > 1) ++ngt1; if (x >= 10) ++ngt10; }
        std::cout << std::setprecision(6)
                  << "L=" << L << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load
                  << " ok=" << ok << "/" << n_samples << " imm=" << imm
                  << " nth=" << (ok ? sum_nth / ok : 0) << " nbrok=" << (ok ? sum_nb / ok : 0)
                  << " logtf_mean=" << mltf << " logtf_std=" << sltf
                  << " n_aval=" << all_s.size() << " f_gt1=" << (all_s.empty() ? 0.0 : (double)ngt1 / all_s.size())
                  << " n_ge10=" << ngt10 << " smax=" << smax << " max_res=" << max_res << "\n";
        if (!out_prefix.empty()) {
            std::ofstream fa(out_prefix + "_aval.bin", std::ios::binary);
            fa.write(reinterpret_cast<const char*>(all_s.data()), all_s.size() * sizeof(int32_t));
        }
        return 0;
    }

    if (mode == "dump") {
        if (out_prefix.empty()) { std::cerr << "Need --out for dump\n"; return 1; }
        // Save compact binary files for fast Python feature extraction:
        // 1. <out>_meta.csv: sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,brok_offset
        // 2. <out>_events.bin: struct { double t, dt, G; int32_t s, nbrok, trig_bond; uint8_t trig_isl, pad[3]; }
        // 3. <out>_broken.bin: struct { int32_t bond_id, ev_id; }
        // 4. <out>_bonds.bin: header int32 L, N_bonds; then double x, y; int32 layer, dir, u, v for each bond
        std::ofstream fm(out_prefix + "_meta.csv");
        fm << "sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,ev_count,brok_offset,brok_count\n";
        fm << std::setprecision(15);
        std::ofstream fe(out_prefix + "_events.bin", std::ios::binary);
        std::ofstream fb(out_prefix + "_broken.bin", std::ios::binary);
        {
            std::ofstream fl(out_prefix + "_bonds.bin", std::ios::binary);
            int32_t hdr[2] = {lat.L, lat.N_bonds};
            fl.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
            for (int b = 0; b < lat.N_bonds; ++b) {
                double xy[2] = {lat.bonds[b].x, lat.bonds[b].y};
                int32_t ld[4] = {lat.bonds[b].layer, lat.bonds[b].dir, lat.bonds[b].u, lat.bonds[b].v};
                fl.write(reinterpret_cast<const char*>(xy), sizeof(xy));
                fl.write(reinterpret_cast<const char*>(ld), sizeof(ld));
            }
        }
        struct EvRec { double t, dt, G; int32_t s, nbrok, trig_bond; int32_t trig_isl; };
        struct BrRec { int32_t bond_id, ev_id; };
        uint64_t ev_off = 0, br_off = 0;
        int imm = 0;
        double max_res = 0.0;
        for (int s = 0; s < n_samples; ++s) {
            CreepSummary r = run_creep(sol, seed0 + s, dist, k, eta_std, I_load, T, use_sample_Ip != 0, I_frac, true);
            if (r.immediate_fail) ++imm;
            max_res = std::max(max_res, r.max_res);
            uint64_t ec = r.ev_t.size();
            uint64_t bc = r.broken_order.size();
            fm << s << "," << r.seed << "," << r.Ip << "," << r.I_load << "," << r.scale_shift << ","
               << (r.immediate_fail ? 1 : 0) << "," << r.n_init_broken << "," << r.n_thermal << ","
               << r.n_total_broken << "," << r.t_fail << "," << r.final_aval_size << "," << r.max_res << ","
               << ev_off << "," << ec << "," << br_off << "," << bc << "\n";
            for (size_t i = 0; i < ec; ++i) {
                EvRec er{r.ev_t[i], r.ev_dt[i], r.ev_G[i], r.ev_s[i], r.ev_nbrok[i], r.ev_trig_bond[i], (int32_t)r.ev_trig_in_island[i]};
                fe.write(reinterpret_cast<const char*>(&er), sizeof(er));
            }
            for (size_t i = 0; i < bc; ++i) {
                BrRec br{r.broken_order[i], r.broken_ev_id[i]};
                fb.write(reinterpret_cast<const char*>(&br), sizeof(br));
            }
            ev_off += ec;
            br_off += bc;
        }
        std::cout << "DUMP DONE: L=" << L << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load
                  << " n=" << n_samples << " imm=" << imm << " ev_total=" << ev_off
                  << " brok_total=" << br_off << " max_res=" << max_res << "\n";
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
