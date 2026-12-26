// Components of the triangular lozenge flip graph by vertex deletion.
// This is independent of dimer_enum.cpp. See solution.md, Section 5.3.
// g++ -std=c++17 -O3 -o tri_components tri_components.cpp
// ./tri_components [--include-8x8 | --self-test]
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <unordered_set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using Mask = std::uint64_t;
using Count = std::uint64_t;

void require(bool ok) {
    if (!ok) throw std::logic_error("inconsistent lozenge recursion");
}
void add(Count& a, Count b) {
    if (b > std::numeric_limits<Count>::max() - a) throw std::overflow_error("count");
    a += b;
}
Mask bit(int a) { return Mask(1) << a; }
int first(Mask m) { return __builtin_ctzll(m); } // only for nonempty m
constexpr int dx[6] = {1, 0, -1, -1, 0, 1};
constexpr int dy[6] = {0, 1, 1, 0, -1, -1};

// Three bit planes store the direction (0..5) of the mate at each vertex.
// Disjoint submatchings can be joined by a bitwise OR.
struct Matching {
    Mask plane[3]{};
    int dir(int v) const {
        return int(((plane[0] >> v) & 1) | (((plane[1] >> v) & 1) << 1)
                   | (((plane[2] >> v) & 1) << 2));
    }
    void set(int v, int d) {
        for (int i = 0; i < 3; ++i)
            if ((d >> i) & 1) plane[i] |= bit(v);
    }
    Matching operator|(const Matching& b) const {
        return {{plane[0] | b.plane[0], plane[1] | b.plane[1], plane[2] | b.plane[2]}};
    }
};
struct Edge {
    int other;
    Mask ends;
    Matching dimer;
};
struct Lozenge {
    Mask vertices;
    int i, j;             // directions at its least vertex
    Matching across_i, across_j;  // opposite to these edges
};
struct Group {
    Count size;
    Matching rep;
};
struct Node {
    std::vector<Group> groups;
    // For a node with multiple components, jump[d] is the start of the
    // map from components with first direction d to this node's groups.
    std::vector<std::uint32_t> jump;
};
struct UnionFind {
    std::vector<std::size_t> parent;
    explicit UnionFind(std::size_t n): parent(n) {
        for (std::size_t i = 0; i < n; ++i) parent[i] = i;
    }
    std::size_t root(std::size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void join(std::size_t i, std::size_t j) { parent[root(i)] = root(j); }
};

class Torus {
    int w, h, n;
    std::array<std::array<Edge, 6>, 64> edge{};
    std::array<std::vector<Lozenge>, 64> loops;
    std::unordered_map<Mask, Node> memo;

    int vertex(int x, int y) const { return (x+w)%w*h + (y+h)%h; }

    // Locate a known perfect matching in a previously solved subproblem.
    // Directions at vertices outside g are ignored.
    std::size_t locate(Mask g, const Matching& m) const {
        const auto& node = memo.at(g);
        require(!node.groups.empty());
        if (node.groups.size() == 1) return 0;
        int a = first(g), d = m.dir(a);
        require(d < 6 && (g & bit(edge[a][d].other)));
        auto child = locate(g ^ edge[a][d].ends, m);
        return node.jump.at(node.jump[d] + child);
    }

    const Node& solve(Mask g) {
        auto found = memo.find(g);
        if (found != memo.end()) return found->second;
        const int a = first(g);

        // Fix a's mate. Moves avoiding a preserve the chosen dimer and
        // reduce to lozenge flips on the residual induced graph.
        std::vector<Group> copies;
        std::size_t offset[7]{};
        for (int d = 0; d < 6; ++d) {
            const Edge& e = edge[a][d];
            if (g & bit(e.other)) {
                for (const Group& c : solve(g ^ e.ends).groups)
                    copies.push_back({c.size, c.rep | e.dimer});
            }
            offset[d+1] = copies.size();
        }
        UnionFind parent(copies.size());

        // Moves involving a. Restoring the two opposite pairs on the
        // lozenge maps each residual component to one pair of branches.
        for (const auto& q : loops[a]) {
            const int i = q.i, j = q.j;
            if ((q.vertices & g) != q.vertices || offset[i] == offset[i+1]
                    || offset[j] == offset[j+1]) continue;
            Mask left = g ^ edge[a][i].ends, right = g ^ edge[a][j].ends;
            for (const Group& t : solve(g ^ q.vertices).groups) {
                auto u = offset[i] + locate(left, t.rep | q.across_i);
                auto v = offset[j] + locate(right, t.rep | q.across_j);
                require(u < offset[i+1] && v < offset[j+1]);
                parent.join(u, v);
            }
        }

        // Aggregate multiplicities and keep one witness per component.
        Node result;
        std::vector<std::size_t> label(copies.size(), copies.size());
        for (std::size_t i = 0; i < copies.size(); ++i) {
            auto r = parent.root(i);
            if (label[r] == copies.size()) {
                label[r] = result.groups.size();
                result.groups.push_back(copies[i]);
            } else {
                add(result.groups[label[r]].size, copies[i].size);
            }
        }
        if (result.groups.size() > 1) {
            require(6 + copies.size() < std::numeric_limits<std::uint32_t>::max());
            result.jump.resize(6 + copies.size());
            for (int d = 0; d < 6; ++d) result.jump[d] = std::uint32_t(6+offset[d]);
            for (std::size_t i = 0; i < copies.size(); ++i)
                result.jump[6+i] = std::uint32_t(label[parent.root(i)]);
        }
        return memo.emplace(g, std::move(result)).first->second;
    }

    // Check that the representative is a genuine matching and count
    // unsigned crossings of each seam modulo two.
    std::pair<int,int> sector(const Matching& m) const {
        int sx = 0, sy = 0;
        for (int a = 0; a < n; ++a) {
            int d = m.dir(a);
            require(d < 6 && m.dir(edge[a][d].other) == (d+3)%6);
            if (a/h == w-1 && dx[d] == 1) sx ^= 1;
            if (a%h == h-1 && dy[d] == 1) sy ^= 1;
        }
        return {sx,sy};
    }

public:
    Torus(int width, int height): w(width), h(height), n(w*h) {
        require(w >= 4 && h >= 4 && n <= 64 && w%2 == 0 && h%2 == 0);
        for (int a = 0; a < n; ++a) {
            for (int i = 0; i < 6; ++i) {
                int b = vertex(a/h + dx[i], a%h + dy[i]);
                Matching m;
                m.set(a,i);
                m.set(b,(i+3)%6);
                edge[a][i] = {b,bit(a) | bit(b),m};
            }
        }
        // For every pair of nonparallel unit vectors span one lozenge.
        // Store it only at its least vertex, as only that pivot can use it.
        int count = 0;
        for (int a = 0; a < n; ++a) {
            for (int i = 0; i < 6; ++i) for (int j = i+1; j < 6; ++j) {
                if (j == i+3) continue;
                int b = edge[a][i].other, d = edge[a][j].other;
                int c = edge[b][j].other;
                require(c == edge[d][i].other);
                if (a != std::min({a,b,c,d})) continue;
                Mask q = bit(a) | bit(b) | bit(c) | bit(d);
                loops[a].push_back({q,i,j,edge[d][i].dimer,edge[b][j].dimer});
                ++count;
            }
        }
        require(count == 3*n);
        // The empty graph has a single perfect matching.
        memo[0].groups.push_back({1,Matching{}});
    }

    void self_test();

    void run(bool transposed) {
        const Mask full = n == 64 ? ~Mask(0) : bit(n)-1;
        auto& groups = solve(full).groups;
        std::map<std::pair<int,int>,std::vector<Count>> sizes;
        Count total = 0;
        for (const auto& c : groups) {
            auto s = sector(c.rep);
            if (transposed) std::swap(s.first,s.second);
            add(total,c.size);
            sizes[s].push_back(c.size);
        }
        std::cout << (transposed?h:w) << "x" << (transposed?w:h) << " matchings=" << total
                  << " subgraphs=" << memo.size() << "\n";
        for (auto& [s,counts] : sizes) {
            std::sort(counts.begin(),counts.end(),std::greater<Count>());
            std::cout << "  " << s.first << s.second << " N4=" << counts.size() << " sizes=";
            for (std::size_t i = 0; i < counts.size(); ++i)
                std::cout << (i ? "," : "") << counts[i];
            std::cout << "\n";
        }
        std::cout << std::flush;
    }
};

// Exhaustive regression test on 4x4, including every even induced subgraph.
// Construct a separate graph with one bit per edge. Enumerate its matchings
// by choosing the largest remaining vertex, then traverse the flip graph by
// breadth first search. Only the final comparison uses the recursive labels.
void Torus::self_test() {
    require(w == 4 && h == 4);
    constexpr int N = 16;
    Mask id[N][N]{};
    std::vector<std::pair<int,int>> edges;
    auto index = [](int x, int y) { return 4*((x+4)%4) + (y+4)%4; };
    const int steps[3][2] = {{1,0}, {0,1}, {1,-1}};
    for (int u = 0; u < N; ++u) {
        for (const auto& step : steps) {
            int v = index(u/4+step[0], u%4+step[1]);
            require(!id[u][v]);
            id[u][v] = id[v][u] = bit(int(edges.size()));
            edges.emplace_back(u,v);
        }
    }
    // Translate each positive edge along each other positive axis once.
    std::vector<std::pair<Mask,Mask>> flips;
    for (int a = 0; a < N; ++a) {
        for (int i = 0; i < 3; ++i) for (int j = i+1; j < 3; ++j) {
            int b = index(a/4+steps[i][0], a%4+steps[i][1]);
            int d = index(a/4+steps[j][0], a%4+steps[j][1]);
            int c = index(b/4+steps[j][0], b%4+steps[j][1]);
            flips.emplace_back(id[a][b] | id[c][d], id[b][c] | id[d][a]);
        }
    }
    auto decode = [&](Mask m) {
        Matching rep;
        while (m) {
            auto [u,v] = edges.at(first(m));
            m &= m-1;
            int d = 0;
            while (d < 6 && edge[u][d].other != v) ++d;
            require(d < 6);
            rep.set(u,d);
            rep.set(v,(d+3)%6);
        }
        return rep;
    };
    std::unordered_set<Mask> pending;
    auto enumerate = [&](auto&& rec, Mask g, Mask m) -> void {
        if (!g) {
            require(pending.insert(m).second);
            return;
        }
        int u = 63 - __builtin_clzll(g);
        Mask rest = g ^ bit(u);
        for (int v = 0; v < u; ++v)
            if ((rest & bit(v)) && id[u][v]) rec(rec, rest ^ bit(v), m | id[u][v]);
    };
    std::size_t tested = 0, total = 0;
    for (Mask g = 0; g < bit(N); ++g) {
        if (__builtin_popcountll(g) % 2) continue;
        ++tested;
        const auto& groups = solve(g).groups;
        enumerate(enumerate, g, 0);
        total += pending.size();
        std::vector<bool> seen(groups.size(),false);
        while (!pending.empty()) {
            std::queue<Mask> bfs;
            bfs.push(*pending.begin());
            pending.erase(bfs.front());
            auto label = locate(g,decode(bfs.front()));
            require(label < groups.size() && !seen[label]);
            seen[label] = true;
            Count size = 0;
            while (!bfs.empty()) {
                Mask m = bfs.front();
                bfs.pop();
                ++size;
                require(locate(g,decode(m)) == label);
                for (auto [r,s] : flips) {
                    if ((m & r) == r || (m & s) == s) {
                        Mask next = m ^ r ^ s;
                        if (pending.erase(next)) bfs.push(next);
                    }
                }
            }
            require(size == groups[label].size);
        }
        for (bool found : seen) require(found);
    }
    std::cout << "4x4: " << tested << " even vertex sets, " << total
              << " matchings. All component labels and sizes agree with BFS.\n";
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        Torus(4,4).self_test();
        return 0;
    }
    if (argc > 2 || (argc == 2 && std::string(argv[1]) != "--include-8x8")) {
        std::cerr << "Usage: ./tri_components [--include-8x8 | --self-test]\n";
        return 1;
    }
    // Put the smaller width in the inner index to reduce the memo table.
    Torus(4,4).run(false);
    Torus(6,4).run(true);
    Torus(8,4).run(true);
    Torus(6,6).run(false);
    if (argc == 2) Torus(8,8).run(false);
}
