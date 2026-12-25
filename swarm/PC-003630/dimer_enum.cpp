// Exact dimer covering enumerator & connected components for periodic lattices
// Supports: square (Lx x Ly), honeycomb (Lx x Ly unit cells, V=2*Lx*Ly),
//           triangular (Lx x Ly), cubic (Lx x Ly x Lz).
// Uses compact edge/partner representation + DFS alternating-cycle DSU (no graph edge list stored).
// Compile: g++ -O3 -std=c++17 -o dimer_enum dimer_enum.cpp

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

struct Lattice {
    std::string type;
    int Lx, Ly, Lz;
    int V;
    int n_wind;
    std::vector<std::vector<int>> adj;
    // Edge (u, v) -> winding vector contribution (from u to v, signed)
    // For bipartite lattices, orient B->W (color[u]==0 -> color[v]==1).
    // For triangular, Z2 x Z2 crossing parity (mod 2).
    std::vector<int> color; // 0=B, 1=W (bipartite)
    std::vector<std::vector<std::array<int, 3>>> edge_wind; // aligned with adj
    // Also map (u,v) -> edge id for compact representation if needed
    int E;
    std::vector<std::pair<int,int>> edges;
    std::vector<std::vector<int>> adj_eid;
};

static inline int modp(int a, int m) { return ((a % m) + m) % m; }

Lattice build_square(int Lx, int Ly) {
    Lattice L;
    L.type = "square"; L.Lx = Lx; L.Ly = Ly; L.Lz = 1; L.V = Lx * Ly; L.n_wind = 2;
    L.adj.resize(L.V); L.edge_wind.resize(L.V); L.adj_eid.resize(L.V); L.color.resize(L.V);
    auto idx = [&](int x, int y){ return modp(x, Lx) * Ly + modp(y, Ly); };
    for (int x = 0; x < Lx; x++)
        for (int y = 0; y < Ly; y++)
            L.color[idx(x, y)] = (x + y) & 1;
    auto add_edge = [&](int u, int v, int wx, int wy) {
        if (u > v) { std::swap(u, v); wx = -wx; wy = -wy; }
        // Avoid duplicate edges on L=2
        int eid = (int)L.edges.size();
        L.edges.push_back({u, v});
        L.adj[u].push_back(v); L.adj_eid[u].push_back(eid); L.edge_wind[u].push_back({wx, wy, 0});
        L.adj[v].push_back(u); L.adj_eid[v].push_back(eid); L.edge_wind[v].push_back({-wx, -wy, 0});
    };
    for (int x = 0; x < Lx; x++) {
        for (int y = 0; y < Ly; y++) {
            int u = idx(x, y);
            // Only add +x and +y to avoid duplicates (note: L>=3 assumed for simple graph)
            add_edge(u, idx(x+1, y), (x == Lx-1 ? 1 : 0), 0);
            add_edge(u, idx(x, y+1), 0, (y == Ly-1 ? 1 : 0));
        }
    }
    L.E = (int)L.edges.size();
    return L;
}

Lattice build_honeycomb(int Lx, int Ly) {
    Lattice L;
    L.type = "honeycomb"; L.Lx = Lx; L.Ly = Ly; L.Lz = 1; L.V = 2 * Lx * Ly; L.n_wind = 2;
    L.adj.resize(L.V); L.edge_wind.resize(L.V); L.adj_eid.resize(L.V); L.color.resize(L.V);
    auto idxA = [&](int x, int y){ return 2 * (modp(x, Lx) * Ly + modp(y, Ly)); };
    auto idxB = [&](int x, int y){ return 2 * (modp(x, Lx) * Ly + modp(y, Ly)) + 1; };
    for (int x = 0; x < Lx; x++)
        for (int y = 0; y < Ly; y++) {
            L.color[idxA(x, y)] = 0;
            L.color[idxB(x, y)] = 1;
        }
    auto add_ab = [&](int a, int b, int wx, int wy) {
        int eid = (int)L.edges.size();
        L.edges.push_back({a, b});
        L.adj[a].push_back(b); L.adj_eid[a].push_back(eid); L.edge_wind[a].push_back({wx, wy, 0});
        L.adj[b].push_back(a); L.adj_eid[b].push_back(eid); L.edge_wind[b].push_back({-wx, -wy, 0});
    };
    for (int x = 0; x < Lx; x++) {
        for (int y = 0; y < Ly; y++) {
            int a = idxA(x, y);
            add_ab(a, idxB(x, y), 0, 0);
            add_ab(a, idxB(x-1, y), (x == 0 ? -1 : 0), 0);
            add_ab(a, idxB(x, y-1), 0, (y == 0 ? -1 : 0));
        }
    }
    L.E = (int)L.edges.size();
    return L;
}

Lattice build_triangular(int Lx, int Ly) {
    Lattice L;
    L.type = "triangular"; L.Lx = Lx; L.Ly = Ly; L.Lz = 1; L.V = Lx * Ly; L.n_wind = 2;
    L.adj.resize(L.V); L.edge_wind.resize(L.V); L.adj_eid.resize(L.V); L.color.assign(L.V, 0);
    auto idx = [&](int x, int y){ return modp(x, Lx) * Ly + modp(y, Ly); };
    auto add_e = [&](int u, int v, int wx, int wy) {
        int eid = (int)L.edges.size();
        L.edges.push_back({u, v});
        L.adj[u].push_back(v); L.adj_eid[u].push_back(eid); L.edge_wind[u].push_back({wx, wy, 0});
        L.adj[v].push_back(u); L.adj_eid[v].push_back(eid); L.edge_wind[v].push_back({wx, wy, 0});
    };
    for (int x = 0; x < Lx; x++) {
        for (int y = 0; y < Ly; y++) {
            int u = idx(x, y);
            add_e(u, idx(x+1, y), (x == Lx-1 ? 1 : 0), 0);
            add_e(u, idx(x, y+1), 0, (y == Ly-1 ? 1 : 0));
            add_e(u, idx(x+1, y-1), (x == Lx-1 ? 1 : 0), (y == 0 ? 1 : 0));
        }
    }
    L.E = (int)L.edges.size();
    return L;
}

Lattice build_cubic(int Lx, int Ly, int Lz) {
    Lattice L;
    L.type = "cubic"; L.Lx = Lx; L.Ly = Ly; L.Lz = Lz; L.V = Lx * Ly * Lz; L.n_wind = 3;
    L.adj.resize(L.V); L.edge_wind.resize(L.V); L.adj_eid.resize(L.V); L.color.resize(L.V);
    auto idx = [&](int x, int y, int z){ return (modp(x, Lx) * Ly + modp(y, Ly)) * Lz + modp(z, Lz); };
    for (int x = 0; x < Lx; x++)
        for (int y = 0; y < Ly; y++)
            for (int z = 0; z < Lz; z++)
                L.color[idx(x, y, z)] = (x + y + z) & 1;
    auto add_e = [&](int u, int v, int wx, int wy, int wz) {
        if (L.color[u] == 1) { std::swap(u, v); wx = -wx; wy = -wy; wz = -wz; }
        int eid = (int)L.edges.size();
        L.edges.push_back({u, v});
        L.adj[u].push_back(v); L.adj_eid[u].push_back(eid); L.edge_wind[u].push_back({wx, wy, wz});
        L.adj[v].push_back(u); L.adj_eid[v].push_back(eid); L.edge_wind[v].push_back({-wx, -wy, -wz});
    };
    for (int x = 0; x < Lx; x++)
        for (int y = 0; y < Ly; y++)
            for (int z = 0; z < Lz; z++) {
                int u = idx(x, y, z);
                // Note: if L==2, skip duplicate wrap? NO, on 2x2x2 torus each direction wraps back, keep simple by checking!
                if (Lx >= 3 || x == 0) add_e(u, idx(x+1, y, z), (x == Lx-1 ? 1 : 0), 0, 0);
                if (Ly >= 3 || y == 0) add_e(u, idx(x, y+1, z), 0, (y == Ly-1 ? 1 : 0), 0);
                if (Lz >= 3 || z == 0) add_e(u, idx(x, y, z+1), 0, 0, (z == Lz-1 ? 1 : 0));
            }
    L.E = (int)L.edges.size();
    return L;
}

// Compute winding vector of a matching (partner[])
// For bipartite: sum of edge_wind along B->W edges (equals flux through cut plane!).
// For triangular: Z2 x Z2 parity of crossings mod 2.
std::array<int, 3> compute_winding(const Lattice& L, const int* partner) {
    // Track if lattice is actually bipartite (cubic with any odd side is non-bipartite!)
    bool nonbip = (L.type == "triangular") ||
                  (L.type == "cubic" && ((L.Lx & 1) || (L.Ly & 1) || (L.Lz & 1)));
    std::array<int, 3> w{0, 0, 0};
    for (int u = 0; u < L.V; u++) {
        int v = partner[u];
        if (!nonbip) {
            if (L.color[u] != 0) continue; // only B -> W
        } else {
            if (u > v) continue;
        }
        for (size_t k = 0; k < L.adj[u].size(); k++) {
            if (L.adj[u][k] == v) {
                w[0] += L.edge_wind[u][k][0];
                w[1] += L.edge_wind[u][k][1];
                w[2] += L.edge_wind[u][k][2];
                break;
            }
        }
    }
    if (nonbip) { w[0] &= 1; w[1] &= 1; w[2] &= 1; }
    return w;
}

// Compact key for a matching: sorted packed uint64_t array of edge ids? Even smaller:
// Store edge-id bitset in 2 uint64_t (supports E <= 128; Tri 6x6 has E=108, Hc 6x6 has E=108, Sq 6x6 has E=72, Cubic 4x4x2 has E=96!).
struct Key128 {
    uint64_t lo = 0, hi = 0;
    bool operator==(const Key128& o) const { return lo == o.lo && hi == o.hi; }
    void flip(int eid) {
        if (eid < 64) lo ^= (uint64_t(1) << eid);
        else hi ^= (uint64_t(1) << (eid - 64));
    }
};

struct Key128Hash {
    size_t operator()(const Key128& k) const {
        uint64_t x = k.lo ^ (k.hi * 0x9e3779b97f4a7c15ULL + 0xbf58476d1ce4e5b9ULL);
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27; x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return (size_t)x;
    }
};

// Open-addressing hash table mapping Key128 -> int32_t id (saves huge memory vs std::unordered_map!)
struct FlatMap {
    std::vector<Key128> keys;
    std::vector<int32_t> vals;
    size_t mask = 0;
    FlatMap(size_t cap_pow2) {
        keys.assign(cap_pow2, Key128{});
        vals.assign(cap_pow2, -1);
        mask = cap_pow2 - 1;
    }
    void insert(Key128 k, int32_t v) {
        size_t i = Key128Hash{}(k) & mask;
        while (vals[i] != -1) i = (i + 1) & mask;
        keys[i] = k; vals[i] = v;
    }
    int32_t find(Key128 k) const {
        size_t i = Key128Hash{}(k) & mask;
        while (vals[i] != -1) {
            if (keys[i] == k) return vals[i];
            i = (i + 1) & mask;
        }
        return -1;
    }
};

struct DSU {
    std::vector<int32_t> p, sz;
    DSU(int32_t n) : p(n), sz(n, 1) { for (int32_t i = 0; i < n; i++) p[i] = i; }
    int32_t find(int32_t x) {
        while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
        return x;
    }
    void unite(int32_t a, int32_t b) {
        a = find(a); b = find(b);
        if (a == b) return;
        if (sz[a] < sz[b]) std::swap(a, b);
        p[b] = a; sz[a] += sz[b];
    }
};

// Enumerate all perfect matchings using MRV (minimum remaining value) backtracking
using u128 = unsigned __int128;

void enum_matchings(const Lattice& L, u128& used, int* partner, Key128& cur,
                    std::vector<Key128>& out, bool count_only, uint64_t& cnt, uint64_t limit) {
    if (limit && cnt >= limit) return;
    // Pick unmatched vertex with fewest unmatched neighbors
    int best_u = -1, best_deg = 100;
    for (int u = 0; u < L.V; u++) {
        if ((used >> u) & 1) continue;
        int d = 0;
        for (int v : L.adj[u]) if (!((used >> v) & 1)) d++;
        if (d == 0) return;
        if (d < best_deg) { best_deg = d; best_u = u; if (d == 1) break; }
    }
    if (best_u == -1) {
        cnt++;
        if (!count_only) out.push_back(cur);
        return;
    }
    used |= (u128(1) << best_u);
    for (size_t k = 0; k < L.adj[best_u].size(); k++) {
        int v = L.adj[best_u][k];
        if ((used >> v) & 1) continue;
        int eid = L.adj_eid[best_u][k];
        used |= (u128(1) << v);
        partner[best_u] = v; partner[v] = best_u;
        cur.flip(eid);
        enum_matchings(L, used, partner, cur, out, count_only, cnt, limit);
        cur.flip(eid);
        used ^= (u128(1) << v);
    }
    used ^= (u128(1) << best_u);
}

// Reconstruct partner[] and partner_eid[] from Key128
void decode_key(const Lattice& L, const Key128& k, int* partner, int* peid) {
    uint64_t lo = k.lo, hi = k.hi;
    while (lo) {
        int e = __builtin_ctzll(lo); lo &= lo - 1;
        int u = L.edges[e].first, v = L.edges[e].second;
        partner[u] = v; partner[v] = u; peid[u] = peid[v] = e;
    }
    while (hi) {
        int e = 64 + __builtin_ctzll(hi); hi &= hi - 1;
        int u = L.edges[e].first, v = L.edges[e].second;
        partner[u] = v; partner[v] = u; peid[u] = peid[v] = e;
    }
}

// Find all simple alternating cycles of length <= max_len starting at start with dimer (start->p0)
// and unite cur_id with flipped neighbor in DSU (if in same winding sector — enforced by FlatMap or check!).
void unite_alt_cycles(const Lattice& L, int32_t cur_id, const Key128& cur_key,
                      const int* partner, const int* peid, int max_len,
                      const FlatMap& fm, const std::vector<std::array<int,3>>& winds,
                      DSU& dsu, bool require_same_wind) {
    bool nonbip = (L.type == "triangular") ||
                  (L.type == "cubic" && ((L.Lx & 1) || (L.Ly & 1) || (L.Lz & 1)));
    int path_e[32];
    u128 vis = 0;

    auto dfs = [&](auto&& self, int start, int cur, int depth, int w0, int w1, int w2) -> void {
        const auto& nb = L.adj[cur];
        const auto& ne = L.adj_eid[cur];
        const auto& nw = L.edge_wind[cur];
        for (size_t i = 0; i < nb.size(); i++) {
            int nxt = nb[i];
            if (nxt == partner[cur]) continue;
            int eid = ne[i];
            int nw0 = w0 + nw[i][0], nw1 = w1 + nw[i][1], nw2 = w2 + nw[i][2];
            if (nxt == start) {
                if (depth >= 3) {
                    Key128 nk = cur_key;
                    for (int t = 0; t < depth; t++) nk.flip(path_e[t]);
                    nk.flip(eid);
                    int32_t j = fm.find(nk);
                    if (j < 0) {
                        std::cerr << "BUG: flipped matching not found! depth=" << depth << "\n";
                        std::exit(3);
                    }
                    if (!require_same_wind || winds[j] == winds[cur_id]) {
                        dsu.unite(cur_id, j);
                    }
                }
                continue;
            }
            if (depth + 3 <= max_len && !((vis >> nxt) & 1)) {
                int pn = partner[nxt];
                if (!((vis >> pn) & 1)) {
                    if (!nonbip) {
                        if (pn < start) continue;
                    } else {
                        if (nxt < start || pn < start) continue;
                    }
                    int de = peid[nxt];
                    int dw0 = 0, dw1 = 0, dw2 = 0;
                    for (size_t q = 0; q < L.adj[nxt].size(); q++) {
                        if (L.adj[nxt][q] == pn) {
                            dw0 = L.edge_wind[nxt][q][0];
                            dw1 = L.edge_wind[nxt][q][1];
                            dw2 = L.edge_wind[nxt][q][2];
                            break;
                        }
                    }
                    path_e[depth] = eid;
                    path_e[depth + 1] = de;
                    vis |= (u128(1) << nxt) | (u128(1) << pn);
                    self(self, start, pn, depth + 2, nw0 + dw0, nw1 + dw1, nw2 + dw2);
                    vis ^= (u128(1) << nxt) | (u128(1) << pn);
                }
            }
        }
    };

    for (int start = 0; start < L.V; start++) {
        if (!nonbip && L.color[start] != 0) continue;
        int p0 = partner[start];
        if (nonbip && p0 < start) continue;
        int de0 = peid[start];
        int dw0 = 0, dw1 = 0, dw2 = 0;
        for (size_t q = 0; q < L.adj[start].size(); q++) {
            if (L.adj[start][q] == p0) {
                dw0 = L.edge_wind[start][q][0];
                dw1 = L.edge_wind[start][q][1];
                dw2 = L.edge_wind[start][q][2];
                break;
            }
        }
        path_e[0] = de0;
        vis = (u128(1) << start) | (u128(1) << p0);
        dfs(dfs, start, p0, 1, dw0, dw1, dw2);
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: dimer_enum <square|honeycomb|triangular|cubic> Lx Ly [Lz] [--count] [--ells 4,6,8,10] [--limit N]\n";
        return 1;
    }
    std::string type = argv[1];
    int Lx = std::stoi(argv[2]), Ly = std::stoi(argv[3]), Lz = 1;
    int argi = 4;
    if (type == "cubic") { Lz = std::stoi(argv[4]); argi = 5; }
    bool count_only = false;
    uint64_t limit = 0;
    std::vector<int> ells = {4, 6, 8, 10};
    while (argi < argc) {
        std::string a = argv[argi++];
        if (a == "--count") count_only = true;
        else if (a == "--limit") limit = std::stoull(argv[argi++]);
        else if (a == "--ells") {
            ells.clear();
            std::string s = argv[argi++];
            size_t pos = 0;
            while (pos < s.size()) {
                size_t comma = s.find(',', pos);
                ells.push_back(std::stoi(s.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos)));
                if (comma == std::string::npos) break;
                pos = comma + 1;
            }
        }
    }
    Lattice L;
    if (type == "square") L = build_square(Lx, Ly);
    else if (type == "honeycomb") L = build_honeycomb(Lx, Ly);
    else if (type == "triangular") L = build_triangular(Lx, Ly);
    else if (type == "cubic") L = build_cubic(Lx, Ly, Lz);
    else { std::cerr << "Unknown type\n"; return 1; }

    if (L.V > 128 || L.E > 128) {
        std::cerr << "Too large for u128/Key128: V=" << L.V << " E=" << L.E << "\n";
        return 2;
    }
    std::cout << "# " << type << " " << Lx << "x" << Ly << (type=="cubic" ? "x"+std::to_string(Lz) : "")
              << " V=" << L.V << " E=" << L.E << "\n";
    u128 used = 0;
    uint64_t cnt = 0;
    int partner[128]; std::fill(partner, partner + 128, -1);
    int peid[128];
    Key128 cur;
    std::vector<Key128> matchings;
    enum_matchings(L, used, partner, cur, matchings, count_only, cnt, limit);
    std::cout << "Total matchings: " << cnt << (limit && cnt >= limit ? " (HIT LIMIT)" : "") << "\n";
    if (count_only || (limit && cnt >= limit)) return 0;

    size_t cap = 16;
    while (cap < matchings.size() * 2) cap <<= 1;
    FlatMap fm(cap);
    std::vector<std::array<int,3>> winds(matchings.size());
    std::map<std::array<int,3>, std::vector<int32_t>> by_wind;
    for (int32_t i = 0; i < (int32_t)matchings.size(); i++) {
        fm.insert(matchings[i], i);
        decode_key(L, matchings[i], partner, peid);
        winds[i] = compute_winding(L, partner);
        by_wind[winds[i]].push_back(i);
    }
    std::cout << "Winding sectors: " << by_wind.size() << "\n";

    // IMPORTANT: Run DSU for each ell strictly within same winding sector!
    for (int ell : ells) {
        DSU dsu((int32_t)matchings.size());
        for (int32_t i = 0; i < (int32_t)matchings.size(); i++) {
            decode_key(L, matchings[i], partner, peid);
            unite_alt_cycles(L, i, matchings[i], partner, peid, ell, fm, winds, dsu, true);
        }
        std::cout << "\n=== ell = " << ell << " ===\n";
        for (const auto& [w, ids] : by_wind) {
            std::unordered_map<int32_t, int32_t> comp_sz;
            for (int32_t id : ids) comp_sz[dsu.find(id)]++;
            std::vector<int32_t> sizes;
            for (const auto& [r, s] : comp_sz) sizes.push_back(s);
            std::sort(sizes.begin(), sizes.end(), std::greater<int32_t>());
            std::cout << "  W=(" << w[0] << "," << w[1];
            if (L.n_wind == 3) std::cout << "," << w[2];
            std::cout << ")  states=" << ids.size() << "  N_comp=" << sizes.size();
            // compress multiplicities
            std::map<int32_t, int32_t, std::greater<int32_t>> mult;
            for (int32_t s : sizes) mult[s]++;
            std::cout << "  sizes=";
            int printed = 0;
            for (const auto& [s, m] : mult) {
                if (printed++) std::cout << ",";
                if (m > 1) std::cout << m << "x";
                std::cout << s;
                if (printed >= 10) { std::cout << ",..."; break; }
            }
            std::cout << "\n";
        }
    }
    return 0;
}
