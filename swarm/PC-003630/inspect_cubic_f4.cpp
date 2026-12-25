// Inspect ALL 112+ W=0 frozen4 states on 4x4x4, find min-diff pairs,
// check if symmetric difference is non-wrapping and tileable on 8x8x8 / 12x12x12
// to prove exp(Omega(L^3)) or exp(Omega(L^2)) for ell=4 in W=(0,0,0)!
#include <algorithm>
#include <array>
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
        int u = idx(x,y,z); g.color[u] = (x+y+z)&1;
        for (int k=0;k<6;k++) { g.adj[u].push_back(idx(x+d[k][0],y+d[k][1],z+d[k][2])); g.step[u].push_back({d[k][0],d[k][1],d[k][2]}); }
    }
    return g;
}
struct Cyc { int len; int v[6]; };
void find_cycles(const Graph& g, const std::vector<int>& pt, int max_len, std::vector<Cyc>& out, bool hom0_only) {
    out.clear();
    for (int st=0; st<g.V; st++) {
        int p0 = pt[st]; if (p0 < st) continue;
        int dx0=0, dy0=0, dz0=0;
        for (size_t q=0;q<g.adj[st].size();q++) if (g.adj[st][q]==p0) { dx0=g.step[st][q][0]; dy0=g.step[st][q][1]; dz0=g.step[st][q][2]; break; }
        for (size_t i1=0; i1<g.adj[p0].size(); i1++) {
            int n1 = g.adj[p0][i1]; if (n1==st) continue;
            int p1 = pt[n1]; if (p1==st||p1==p0||p1==n1) continue;
            int dx1=dx0+g.step[p0][i1][0], dy1=dy0+g.step[p0][i1][1], dz1=dz0+g.step[p0][i1][2];
            int d1x=0, d1y=0, d1z=0;
            for (size_t q=0;q<g.adj[n1].size();q++) if (g.adj[n1][q]==p1) { d1x=g.step[n1][q][0]; d1y=g.step[n1][q][1]; d1z=g.step[n1][q][2]; break; }
            if (n1>st && p1>st) {
                for (size_t i2=0; i2<g.adj[p1].size(); i2++) {
                    int n2 = g.adj[p1][i2];
                    if (n2==st) {
                        int fx=dx1+d1x+g.step[p1][i2][0], fy=dy1+d1y+g.step[p1][i2][1], fz=dz1+d1z+g.step[p1][i2][2];
                        if (!hom0_only || (fx==0&&fy==0&&fz==0)) out.push_back({4,{st,p0,n1,p1,0,0}});
                    } else if (max_len>=6 && n2!=p0 && n2!=n1 && n2>st) {
                        int p2 = pt[n2]; if (p2==st||p2==p0||p2==n1||p2==p1||p2<st) continue;
                        int dx2=dx1+d1x+g.step[p1][i2][0], dy2=dy1+d1y+g.step[p1][i2][1], dz2=dz1+d1z+g.step[p1][i2][2];
                        int d2x=0, d2y=0, d2z=0;
                        for (size_t q=0;q<g.adj[n2].size();q++) if (g.adj[n2][q]==p2) { d2x=g.step[n2][q][0]; d2y=g.step[n2][q][1]; d2z=g.step[n2][q][2]; break; }
                        for (size_t i3=0; i3<g.adj[p2].size(); i3++) if (g.adj[p2][i3]==st) {
                            int fx=dx2+d2x+g.step[p2][i3][0], fy=dy2+d2y+g.step[p2][i3][1], fz=dz2+d2z+g.step[p2][i3][2];
                            if (!hom0_only || (fx==0&&fy==0&&fz==0)) out.push_back({6,{st,p0,n1,p1,n2,p2}});
                        }
                    }
                }
            }
        }
    }
}
void apply_cyc(std::vector<int>& pt, const Cyc& c) { for (int i=0;i<c.len;i+=2){int a=c.v[i+1],b=c.v[(i+2)%c.len];pt[a]=b;pt[b]=a;} }
void revert_cyc(std::vector<int>& pt, const Cyc& c) { for (int i=0;i<c.len;i+=2){int a=c.v[i],b=c.v[i+1];pt[a]=b;pt[b]=a;} }

int main() {
    Graph g = make_cubic(4, 4, 4);
    std::mt19937 rng(42);
    std::vector<int> init(g.V, -1);
    auto idx = [&](int x,int y,int z){ return (x*4+y)*4+z; };
    for (int x=0;x<4;x++) for (int y=0;y<4;y++) for (int z=0;z<4;z+=2) {
        int a=idx(x,y,z), b=idx(x,y,z+1); init[a]=b; init[b]=a;
    }
    std::vector<Cyc> cycs, cycs2;
    std::set<std::vector<int>> f4set;
    for (int rs=0; rs<1000; rs++) {
        auto pt = init;
        for (int t=0; t<250; t++) {
            find_cycles(g, pt, 6, cycs, true); if (cycs.empty()) break;
            apply_cyc(pt, cycs[rng()%cycs.size()]);
        }
        find_cycles(g, pt, 4, cycs, true);
        int cur = (int)cycs.size();
        for (int step=0; step<800; step++) {
            if (cur == 0) { f4set.insert(pt); break; }
            find_cycles(g, pt, 6, cycs, true); if (cycs.empty()) break;
            auto c = cycs[rng()%cycs.size()];
            apply_cyc(pt, c);
            find_cycles(g, pt, 4, cycs2, true);
            int nc = (int)cycs2.size();
            if (nc <= cur || (rng()%1000 < 35)) cur = nc;
            else revert_cyc(pt, c);
        }
    }
    std::vector<std::vector<int>> v(f4set.begin(), f4set.end());
    std::cout << "Found " << v.size() << " frozen4 states on 4x4x4\n";
    // Check diff-size distribution and inspect diff=16 pairs!
    std::map<int, int> diff_hist;
    int printed = 0;
    for (size_t i=0; i<v.size(); i++) {
        for (size_t j=i+1; j<v.size(); j++) {
            int df = 0;
            for (int u=0; u<64; u++) if (v[i][u] != v[j][u]) df++;
            diff_hist[df]++;
            if (df == 16 && printed < 3) {
                printed++;
                std::cout << "\n=== Pair diff=16 (i="<<i<<", j="<<j<<") ===\n";
                // Decompose symmetric difference into cycles
                std::vector<bool> vis(64, false);
                for (int u=0; u<64; u++) if (v[i][u]!=v[j][u] && !vis[u]) {
                    std::cout << "  cycle:";
                    int cur=u, dx=0, dy=0, dz=0;
                    int step=0;
                    while (!vis[cur]) {
                        vis[cur]=true;
                        int x=cur/16, y=(cur/4)%4, z=cur%4;
                        std::cout << " ("<<x<<","<<y<<","<<z<<")";
                        int nxt = (step%2==0) ? v[i][cur] : v[j][cur];
                        int nx=nxt/16, ny=(nxt/4)%4, nz=nxt%4;
                        int sdx=nx-x; if(sdx==3)sdx=-1; else if(sdx==-3)sdx=1;
                        int sdy=ny-y; if(sdy==3)sdy=-1; else if(sdy==-3)sdy=1;
                        int sdz=nz-z; if(sdz==3)sdz=-1; else if(sdz==-3)sdz=1;
                        dx+=sdx; dy+=sdy; dz+=sdz;
                        cur=nxt; step++;
                    }
                    std::cout << "  len="<<step<<" homology=("<<dx<<","<<dy<<","<<dz<<")\n";
                }
            }
        }
    }
    std::cout << "\nDiff histogram (smallest 10): ";
    int cnt=0;
    for (auto& [df, c] : diff_hist) { if (cnt++<10) std::cout << df << ":" << c << " "; }
    std::cout << "\n";

    // Also test: tile v[i] onto 8x8x8 and check if replacing ONE 4x4x4 octant (with ANY other v[j] that matches on the cut faces!) keeps cyc4==0!
    // Even simpler: find pairs (i, j) whose differing edges stay strictly inside [0..3]^3 AND don't cross x=0/3, y=0/3, or z=0/3!
    // Check across ALL pairs (i, j) and ALL translations (tx,ty,tz) of v[i] and v[j]!
    int good_vol_pair = 0;
    for (size_t i=0; i<v.size(); i++) {
        // Test if flipping a 16-cycle in v[0] or any v[i] creates a valid 8x8x8 frozen4!
        // Specifically check if ALL edges of diff(i,j) have NO crossing of x=3->0, y=3->0, z=3->0!
        for (size_t j=i+1; j<v.size(); j++) {
            bool cross=false; int df=0;
            for (int u=0; u<64; u++) {
                if (v[i][u] == v[j][u]) continue;
                df++;
                for (int w : {v[i][u], v[j][u]}) {
                    int ux=u/16, uy=(u/4)%4, uz=u%4;
                    int wx=w/16, wy=(w/4)%4, wz=w%4;
                    if (std::abs(ux-wx)==3 || std::abs(uy-wy)==3 || std::abs(uz-wz)==3) { cross=true; break; }
                }
                if (cross) break;
            }
            if (!cross && df > 0) {
                good_vol_pair++;
                if (good_vol_pair <= 3)
                    std::cout << "NON-CROSSING PAIR! i="<<i<<" j="<<j<<" df="<<df<<"\n";
            }
        }
    }
    std::cout << "Non-crossing pairs inside [0..3]^3: " << good_vol_pair << "\n";
    // Also print one full W=0 frozen4 state to inspect structure (is it the 2D-stacked or 3D Noflip4?)
    int nx=0, ny=0, nz=0;
    for (int u=0;u<64;u++) if (v[0][u]>u) {
        int d = std::abs(u-v[0][u]);
        if (d==1||d==3) nz++; else if (d==4||d==12) ny++; else nx++;
    }
    std::cout << "\nv[0] counts (nx,ny,nz)=("<<nx<<","<<ny<<","<<nz<<")\n";
    // Check counts across all v
    std::map<std::array<int,3>, int> dhist;
    for (const auto& pt : v) {
        int a=0,b=0,c=0;
        for (int u=0;u<64;u++) if (pt[u]>u) {
            int d = std::abs(u-pt[u]);
            if (d==1||d==3) c++; else if (d==4||d==12) b++; else a++;
        }
        dhist[{a,b,c}]++;
    }
    for (auto& [k, c] : dhist) std::cout << "  (nx,ny,nz)=("<<k[0]<<","<<k[1]<<","<<k[2]<<"): "<<c<<"\n";
    return 0;
}
