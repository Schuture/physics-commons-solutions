// Reconstruct the exact 4x4x4 frozen4 state v[12] from inspect_cubic_f4 (same seed 42),
// print its (y,z) structure, and test shifting ANY subset of its x-lines on 4x4x4 and 8x8x8!
// Also test whether those 4-cycles (shifted lines) preserve cyc4==0 AND check cyc6!
#include <algorithm>
#include <array>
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
    auto pt = v[12];
    std::cout << "=== v[12] floor by floor (z=0..3, rows=y=0..3, cols=x=0..3) ===\n";
    for (int z=0; z<4; z++) {
        std::cout << "z=" << z << ":\n";
        for (int y=0; y<4; y++) {
            std::cout << "  ";
            for (int x=0; x<4; x++) {
                int u = idx(x,y,z), w = pt[u];
                int wx=w/16, wy=(w/4)%4, wz=w%4;
                int dx=wx-x; if(dx==3)dx=-1; else if(dx==-3)dx=1;
                int dy=wy-y; if(dy==3)dy=-1; else if(dy==-3)dy=1;
                int dz=wz-z; if(dz==3)dz=-1; else if(dz==-3)dz=1;
                if (dx==1) std::cout << " +x";
                else if (dx==-1) std::cout << " -x";
                else if (dy==1) std::cout << " +y";
                else if (dy==-1) std::cout << " -y";
                else if (dz==1) std::cout << " +z";
                else std::cout << " -z";
            }
            std::cout << "\n";
        }
    }
    // Check ALL 2^4 = 16 independent shifts of the 4 pure x-lines in v[12]!
    std::vector<std::pair<int,int>> lines = {{0,2},{1,0},{2,2},{3,0}};
    std::cout << "\n=== Testing ALL 16 independent shifts of x-lines in v[12] on 4x4x4 ===\n";
    for (int mask=0; mask<16; mask++) {
        auto p2 = pt;
        for (int li=0; li<4; li++) if ((mask>>li)&1) {
            int y = lines[li].first, z = lines[li].second;
            int u0=idx(0,y,z), u1=idx(1,y,z), u2=idx(2,y,z), u3=idx(3,y,z);
            int p0=p2[u0], p1=p2[u1], p2v=p2[u2], p3=p2[u3];
            // Shift along x by +1
            if (p0==u1 && p2v==u3) { p2[u1]=u2; p2[u2]=u1; p2[u3]=u0; p2[u0]=u3; }
            else { p2[u0]=u1; p2[u1]=u0; p2[u2]=u3; p2[u3]=u2; }
        }
        find_cycles(g, p2, 4, cycs, true);
        find_cycles(g, p2, 6, cycs2, true);
        int wx=0;
        for (int u=0;u<64;u++) if (g.color[u]==0) {
            int w=p2[u]; if (u/16==0 && w/16==1) wx++; else if (u/16==1 && w/16==0) wx--;
        }
        std::cout << "  mask=" << mask << " cyc4=" << cycs.size() << " cyc6=" << cycs2.size() << " Wx=" << wx << "\n";
    }
    return 0;
}
