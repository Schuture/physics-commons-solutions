// Test whether cubic LxLxL has exp(Omega(L^3)) strictly frozen (ell=4) configurations
// in W=(0,0,0) via localized trit/6-cycle/8-cycle gadgets inside Noflip4-like periodic blocks,
// and search for frozen(<=6) states with z-dimers (and frozen(<=12) in W=(0,0,0)).
// Compile: g++ -O3 -std=c++17 -o check_cubic_vol_exp check_cubic_vol_exp.cpp

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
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
    for (int i=0; i<c.len; i+=2) { int a=c.v[i+1], b=c.v[(i+2)%c.len]; pt[a]=b; pt[b]=a; }
}
void revert_cyc(std::vector<int>& pt, const Cyc& c) {
    for (int i=0; i<c.len; i+=2) { int a=c.v[i], b=c.v[i+1]; pt[a]=b; pt[b]=a; }
}

std::array<int,3> winding(const Graph& g, const std::vector<int>& pt) {
    std::array<int,3> w{0,0,0};
    for (int u=0; u<g.V; u++) {
        if (g.color[u] != 0) continue;
        int v = pt[u];
        int ux=u/(g.Ly*g.Lz), uy=(u/g.Lz)%g.Ly, uz=u%g.Lz;
        int vx=v/(g.Ly*g.Lz), vy=(v/g.Lz)%g.Ly, vz=v%g.Lz;
        if (ux==0 && vx==1) w[0]++; else if (ux==1 && vx==0) w[0]--;
        if (uy==0 && vy==1) w[1]++; else if (uy==1 && vy==0) w[1]--;
        if (uz==0 && vz==1) w[2]++; else if (uz==1 && vz==0) w[2]--;
    }
    return w;
}

int main() {
    Graph g = make_cubic(4, 4, 4);
    std::mt19937 rng(42);
    std::vector<int> init(g.V, -1);
    auto idx = [&](int x,int y,int z){ return (x*4+y)*4+z; };
    for (int x=0;x<4;x++) for (int y=0;y<4;y++) for (int z=0;z<4;z+=2) {
        int a=idx(x,y,z), b=idx(x,y,z+1); init[a]=b; init[b]=a;
    }

    // 1. Collect many frozen4 states on 4x4x4 AND check if ANY can be connected by a single 6-cycle (trit!)
    std::vector<Cyc> cycs, cycs2;
    std::set<std::vector<int>> f4set;
    for (int rs=0; rs<2000; rs++) {
        auto pt = init;
        for (int t=0; t<250; t++) {
            find_cycles(g, pt, 6, cycs, true);
            if (cycs.empty()) break;
            apply_cyc(pt, cycs[rng()%cycs.size()]);
        }
        find_cycles(g, pt, 4, cycs, true);
        int cur = (int)cycs.size();
        for (int step=0; step<800; step++) {
            if (cur == 0) {
                f4set.insert(pt);
                break;
            }
            find_cycles(g, pt, 6, cycs, true);
            if (cycs.empty()) break;
            auto c = cycs[rng()%cycs.size()];
            apply_cyc(pt, c);
            find_cycles(g, pt, 4, cycs2, true);
            int nc = (int)cycs2.size();
            if (nc <= cur || (rng()%1000 < 35)) cur = nc;
            else revert_cyc(pt, c);
        }
    }
    std::cout << "Found " << f4set.size() << " unique frozen4 states on 4x4x4\n";
    // For each frozen4 state, check if flipping ANY single 6-cycle yields another frozen4 state!
    int trit_pairs = 0;
    std::map<std::array<int,3>, int> wcounts;
    int min_c6 = 1e9;
    std::vector<std::vector<int>> f4vec(f4set.begin(), f4set.end());
    for (const auto& pt : f4vec) {
        wcounts[winding(g, pt)]++;
        find_cycles(g, pt, 6, cycs, true);
        if ((int)cycs.size() < min_c6) min_c6 = (int)cycs.size();
        for (const auto& c : cycs) {
            auto p2 = pt;
            apply_cyc(p2, c);
            find_cycles(g, p2, 4, cycs2, true);
            if (cycs2.empty()) {
                trit_pairs++;
                if (trit_pairs <= 5) {
                    std::cout << "  TRIT BETWEEN TWO FROZEN4 STATES! len=" << c.len << " W=" << winding(g,pt)[0]<<","<<winding(g,pt)[1]<<","<<winding(g,pt)[2] << "\n";
                }
            }
        }
    }
    std::cout << "min_c6 among frozen4=" << min_c6 << " trit_pairs=" << trit_pairs << "\n";
    std::cout << "Winding distribution (top 10):\n";
    std::vector<std::pair<int,std::array<int,3>>> wc;
    for (auto& [w, cnt] : wcounts) wc.push_back({cnt, w});
    std::sort(wc.rbegin(), wc.rend());
    for (size_t i=0; i<std::min<size_t>(10, wc.size()); i++)
        std::cout << "  W=("<<wc[i].second[0]<<","<<wc[i].second[1]<<","<<wc[i].second[2]<<"): "<<wc[i].first<<"\n";

    // 2. Check on 8x8x8: take a periodic frozen4 state, check if ANY local 6-cycle flips keep it frozen4!
    // Wait: better, start from a 4x4x4 frozen4 state with W=(0,0,0), tile it to 8x8x8, verify frozen4,
    // and check ALL local 6-cycles AND check pairs of 6-cycles inside a 4x4x4 subbox!
    std::vector<int> base4;
    for (const auto& pt : f4vec) {
        if (winding(g, pt) == std::array<int,3>{0,0,0}) { base4 = pt; break; }
    }
    if (!base4.empty()) {
        Graph g8 = make_cubic(8, 8, 8);
        auto idx8 = [&](int x,int y,int z){ return (modp(x,8)*8+modp(y,8))*8+modp(z,8); };
        std::vector<int> pt8(g8.V, -1);
        for (int tx=0; tx<8; tx+=4) for (int ty=0; ty<8; ty+=4) for (int tz=0; tz<8; tz+=4) {
            for (int u=0; u<64; u++) {
                int v = base4[u];
                int ux=u/16, uy=(u/4)%4, uz=u%4;
                int vx=v/16, vy=(v/4)%4, vz=v%4;
                int dx=vx-ux, dy=vy-uy, dz=vz-uz;
                if (dx==3) dx=-1; else if (dx==-3) dx=1;
                if (dy==3) dy=-1; else if (dy==-3) dy=1;
                if (dz==3) dz=-1; else if (dz==-3) dz=1;
                int a=idx8(tx+ux,ty+uy,tz+uz), b=idx8(tx+ux+dx,ty+uy+dy,tz+uz+dz);
                pt8[a]=b; pt8[b]=a;
            }
        }
        find_cycles(g8, pt8, 4, cycs, true);
        std::cout << "Tiled 8x8x8 from W=0 4x4x4 frozen4: cyc4=" << cycs.size() << " W=(";
        auto w8 = winding(g8, pt8); std::cout << w8[0]<<","<<w8[1]<<","<<w8[2]<<")\n";
        // Check flipping a single 6-cycle in 8x8x8 -> does ANY yield cyc4==0?
        find_cycles(g8, pt8, 6, cycs, true);
        int ok6 = 0;
        for (const auto& c : cycs) {
            auto p2 = pt8; apply_cyc(p2, c);
            find_cycles(g8, p2, 4, cycs2, true);
            if (cycs2.empty()) ok6++;
        }
        std::cout << "In tiled 8x8x8: total cyc6=" << cycs.size() << " keeping frozen4 after 1 trit=" << ok6 << "\n";
    }

    // 3. Also test minimizing (c4 + c6) on 4x4x4 WITH nz > 0 (just to see if any z-dimer frozen6 exists!)
    int best6 = 1e9;
    std::set<std::vector<int>> f6z;
    for (int rs=0; rs<1000; rs++) {
        auto pt = init;
        for (int t=0; t<200; t++) {
            find_cycles(g, pt, 6, cycs, true);
            if (cycs.empty()) break;
            apply_cyc(pt, cycs[rng()%cycs.size()]);
        }
        find_cycles(g, pt, 6, cycs, true);
        int cur = (int)cycs.size();
        for (int step=0; step<600; step++) {
            if (cur == 0) {
                int nz=0;
                for (int u=0;u<g.V;u++) if (pt[u]>u && (std::abs(u-pt[u])==1||std::abs(u-pt[u])==3)) nz++;
                if (nz>0) f6z.insert(pt);
                break;
            }
            if (cur < best6) best6 = cur;
            auto c = cycs[rng()%cycs.size()];
            apply_cyc(pt, c);
            find_cycles(g, pt, 6, cycs2, true);
            int nc = (int)cycs2.size();
            if (nc <= cur || (rng()%1000 < 25)) { cur = nc; cycs = cycs2; }
            else revert_cyc(pt, c);
        }
    }
    std::cout << "4x4x4 SA frozen6 (with nz>0): best_c46=" << best6 << " found_with_z=" << f6z.size() << "\n";

    // 4. Test flipping 2x2x2 cube-pair / independent 1D lines inside a frozen4 state:
    // Actually check if ANY two distinct W=0 frozen4 states in f4vec have small symmetric difference (no edge leaving a 4x4x4? All are in 4x4x4, check diff size and non-wrapping!)
    int min_diff = 1e9;
    std::vector<std::vector<int>> w0vec;
    for (const auto& pt : f4vec) if (winding(g, pt) == std::array<int,3>{0,0,0}) w0vec.push_back(pt);
    std::cout << "w0vec size = " << w0vec.size() << "\n";
    for (size_t i=0; i<w0vec.size(); i++) {
        for (size_t j=i+1; j<w0vec.size(); j++) {
            int df = 0;
            for (int u=0; u<64; u++) if (w0vec[i][u] != w0vec[j][u]) df++;
            if (df < min_diff) min_diff = df;
        }
    }
    std::cout << "Min differing vertices between two distinct W=0 frozen4 states on 4x4x4: " << min_diff << "\n";
    return 0;
}
