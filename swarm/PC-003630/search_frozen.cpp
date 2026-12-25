// Fast C++ check for:
// 1. Enumerating/searching frozen(<=4) and frozen(<=6) states on Cubic 4x4x4, 6x6x6 (including with z-dimers!)
// 2. Checking Tri 4x4, 4x6, 4x8, 6x6, 8x8 for whether ANY other frozen(<=4) state exists besides butterfly-only
// 3. Testing exact Noflip4-type 4x4x2/4x4x4 periodic tilings for independent local mutations!
// Compile: g++ -O3 -std=c++17 -o search_frozen search_frozen.cpp

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <set>
#include <vector>

struct Graph {
    int Lx, Ly, Lz, V;
    std::vector<std::vector<int>> adj;
    std::vector<std::vector<std::array<int,3>>> step;
    std::vector<int> color;
};

static inline int modp(int a, int m) { return ((a % m) + m) % m; }

Graph make_cubic(int Lx, int Ly, int Lz) {
    Graph g{Lx, Ly, Lz, Lx*Ly*Lz};
    g.adj.resize(g.V); g.step.resize(g.V); g.color.resize(g.V);
    auto idx = [&](int x, int y, int z){ return (modp(x,Lx)*Ly+modp(y,Ly))*Lz+modp(z,Lz); };
    const int d[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for (int x=0;x<Lx;x++) for (int y=0;y<Ly;y++) for (int z=0;z<Lz;z++) {
        int u = idx(x,y,z);
        g.color[u] = (x+y+z)&1;
        for (int k=0;k<6;k++) {
            g.adj[u].push_back(idx(x+d[k][0], y+d[k][1], z+d[k][2]));
            g.step[u].push_back({d[k][0], d[k][1], d[k][2]});
        }
    }
    return g;
}

Graph make_tri(int Lx, int Ly) {
    Graph g{Lx, Ly, 1, Lx*Ly};
    g.adj.resize(g.V); g.step.resize(g.V); g.color.assign(g.V, 0);
    auto idx = [&](int x, int y){ return modp(x,Lx)*Ly+modp(y,Ly); };
    const int d[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{1,-1,0},{-1,1,0}};
    for (int x=0;x<Lx;x++) for (int y=0;y<Ly;y++) {
        int u = idx(x,y);
        for (int k=0;k<6;k++) {
            g.adj[u].push_back(idx(x+d[k][0], y+d[k][1]));
            g.step[u].push_back({d[k][0], d[k][1], 0});
        }
    }
    return g;
}

// Count simple contractible (for cubic) or all (for tri) 4- and 6-cycles
struct Cyc { int len; int v[6]; };

void find_cycles(const Graph& g, const std::vector<int>& pt, int max_len,
                 std::vector<Cyc>& out, bool hom0_only) {
    out.clear();
    int V = g.V;
    for (int st=0; st<V; st++) {
        int p0 = pt[st];
        if (p0 < st) continue;
        int dx0=0, dy0=0, dz0=0;
        for (size_t q=0;q<g.adj[st].size();q++) if (g.adj[st][q]==p0) {
            dx0=g.step[st][q][0]; dy0=g.step[st][q][1]; dz0=g.step[st][q][2]; break;
        }
        for (size_t i1=0; i1<g.adj[p0].size(); i1++) {
            int n1 = g.adj[p0][i1];
            if (n1==st) continue;
            int p1 = pt[n1];
            if (p1==st || p1==p0 || p1==n1) continue;
            int dx1 = dx0 + g.step[p0][i1][0], dy1 = dy0 + g.step[p0][i1][1], dz1 = dz0 + g.step[p0][i1][2];
            int d1x=0, d1y=0, d1z=0;
            for (size_t q=0;q<g.adj[n1].size();q++) if (g.adj[n1][q]==p1) {
                d1x=g.step[n1][q][0]; d1y=g.step[n1][q][1]; d1z=g.step[n1][q][2]; break;
            }
            if (n1 > st && p1 > st) {
                for (size_t i2=0; i2<g.adj[p1].size(); i2++) {
                    int n2 = g.adj[p1][i2];
                    if (n2 == st) {
                        int fx = dx1 + d1x + g.step[p1][i2][0];
                        int fy = dy1 + d1y + g.step[p1][i2][1];
                        int fz = dz1 + d1z + g.step[p1][i2][2];
                        if (!hom0_only || (fx==0 && fy==0 && fz==0))
                            out.push_back({4, {st,p0,n1,p1,0,0}});
                    } else if (max_len >= 6 && n2 != p0 && n2 != n1 && n2 > st) {
                        int p2 = pt[n2];
                        if (p2==st || p2==p0 || p2==n1 || p2==p1 || p2<st) continue;
                        int dx2 = dx1 + d1x + g.step[p1][i2][0];
                        int dy2 = dy1 + d1y + g.step[p1][i2][1];
                        int dz2 = dz1 + d1z + g.step[p1][i2][2];
                        int d2x=0, d2y=0, d2z=0;
                        for (size_t q=0;q<g.adj[n2].size();q++) if (g.adj[n2][q]==p2) {
                            d2x=g.step[n2][q][0]; d2y=g.step[n2][q][1]; d2z=g.step[n2][q][2]; break;
                        }
                        for (size_t i3=0; i3<g.adj[p2].size(); i3++) {
                            if (g.adj[p2][i3] == st) {
                                int fx = dx2 + d2x + g.step[p2][i3][0];
                                int fy = dy2 + d2y + g.step[p2][i3][1];
                                int fz = dz2 + d2z + g.step[p2][i3][2];
                                if (!hom0_only || (fx==0 && fy==0 && fz==0))
                                    out.push_back({6, {st,p0,n1,p1,n2,p2}});
                            }
                        }
                    }
                }
            }
        }
    }
}

void apply_cyc(std::vector<int>& pt, const Cyc& c) {
    for (int i=0; i<c.len; i+=2) {
        int a = c.v[i+1], b = c.v[(i+2)%c.len];
        pt[a] = b; pt[b] = a;
    }
}

void revert_cyc(std::vector<int>& pt, const Cyc& c) {
    for (int i=0; i<c.len; i+=2) {
        int a = c.v[i], b = c.v[i+1];
        pt[a] = b; pt[b] = a;
    }
}

int main() {
    // 1. Search Cubic 4x4x4 for frozen(<=4) states WITH z-dimers (simulated annealing minimizing #4-cycles)
    {
        Graph g = make_cubic(4, 4, 4);
        std::mt19937 rng(12345);
        std::vector<int> init(g.V, -1);
        auto idx = [&](int x,int y,int z){ return (x*4+y)*4+z; };
        for (int x=0;x<4;x++) for (int y=0;y<4;y++) for (int z=0;z<4;z+=2) {
            int a=idx(x,y,z), b=idx(x,y,z+1); init[a]=b; init[b]=a;
        }
        std::vector<Cyc> cycs, cycs2;
        int z_frozen4 = 0, z_frozen6 = 0;
        std::set<std::vector<int>> seen;
        for (int rs=0; rs<200; rs++) {
            auto pt = init;
            // Randomize with 300 4/6-cycle flips
            for (int t=0; t<300; t++) {
                find_cycles(g, pt, 6, cycs, true);
                if (cycs.empty()) break;
                apply_cyc(pt, cycs[rng()%cycs.size()]);
            }
            find_cycles(g, pt, 4, cycs, true);
            int cur = (int)cycs.size();
            for (int step=0; step<1500; step++) {
                if (cur == 0) {
                    if (seen.insert(pt).second) {
                        int nx=0, ny=0, nz=0;
                        for (int u=0;u<g.V;u++) if (pt[u]>u) {
                            int d = std::abs(u - pt[u]);
                            if (d==1 || d==3) nz++;
                            else if (d==4 || d==12) ny++;
                            else nx++;
                        }
                        find_cycles(g, pt, 6, cycs2, true);
                        if (nz > 0) {
                            z_frozen4++;
                            if (cycs2.empty()) z_frozen6++;
                            if (z_frozen4 <= 10)
                                std::cout << "CUBIC 4x4x4 z-frozen4: (nx,ny,nz)=("<<nx<<","<<ny<<","<<nz<<") cyc6="<<cycs2.size()<<"\n";
                        }
                    }
                    break;
                }
                find_cycles(g, pt, 6, cycs, true);
                if (cycs.empty()) break;
                auto& c = cycs[rng()%cycs.size()];
                apply_cyc(pt, c);
                find_cycles(g, pt, 4, cycs2, true);
                int nc = (int)cycs2.size();
                if (nc <= cur || (rng()%1000 < 30)) cur = nc;
                else revert_cyc(pt, c); // revert!
            }
        }
        std::cout << "CUBIC 4x4x4 SA summary: total_unique_frozen4="<<seen.size()<<" with_z_frozen4="<<z_frozen4<<" with_z_frozen6="<<z_frozen6<<"\n";
    }

    // 2. Search Tri 6x6 and 8x8 for ANY frozen(<=4) state via SA (using 4,6-cycles)
    for (int L : {6, 8}) {
        Graph g = make_tri(L, L);
        std::mt19937 rng(777 + L);
        std::vector<int> init(g.V, -1);
        for (int x=0;x<L;x+=2) for (int y=0;y<L;y++) {
            int a=x*L+y, b=(x+1)*L+y; init[a]=b; init[b]=a;
        }
        std::vector<Cyc> cycs, cycs2;
        int best = 1e9;
        std::set<std::vector<int>> seen;
        for (int rs=0; rs<200; rs++) {
            auto pt = init;
            for (int t=0; t<200; t++) {
                find_cycles(g, pt, 6, cycs, false);
                if (cycs.empty()) break;
                apply_cyc(pt, cycs[rng()%cycs.size()]);
            }
            find_cycles(g, pt, 4, cycs, false);
            int cur = (int)cycs.size();
            for (int step=0; step<1000; step++) {
                if (cur < best) best = cur;
                if (cur == 0) { seen.insert(pt); break; }
                find_cycles(g, pt, 6, cycs, false);
                if (cycs.empty()) break;
                auto& c = cycs[rng()%cycs.size()];
                apply_cyc(pt, c);
                find_cycles(g, pt, 4, cycs2, false);
                int nc = (int)cycs2.size();
                if (nc <= cur || (rng()%1000 < 40)) cur = nc;
                else revert_cyc(pt, c);
            }
        }
        std::cout << "TRI " << L << "x" << L << " SA summary: best_c4=" << best << " unique_frozen4=" << seen.size() << "\n";
    }
    return 0;
}
