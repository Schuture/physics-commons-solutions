// Check:
// 1. All frozen4 types found on 4x4x4 (esp. (12,12,8) and (16,4,12)) — do any have > L^2/4 lines or 3D local swaps?
// 2. Check if TWO frozen4 states on 8x8x8 (starting from build_L2_family or (12,12,8)) differ on a finite contractible patch!
// 3. Check if a 3D tiling with BOTH X-lines AND Y-lines (or X-lines + no 6-cycles!) exists on 4x4x4 or 6x6x6!
// 4. Verify build_L2_family has cyc4=0 AND check its exact shortest cycle (cyc6 count) on 4x4x4 and 8x8x8.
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
int count_c4(const Graph& g, const std::vector<int>& pt) {
    int Lx=g.Lx, Ly=g.Ly, Lz=g.Lz;
    auto idx = [&](int x,int y,int z){ return (modp(x,Lx)*Ly+modp(y,Ly))*Lz+modp(z,Lz); };
    int n4 = 0;
    for (int u=0; u<g.V; u++) {
        int p=pt[u]; if (p<u) continue;
        int ux=u/(Ly*Lz), uy=(u/Lz)%Ly, uz=u%Lz;
        int px=p/(Ly*Lz), py=(p/Lz)%Ly, pz=p%Lz;
        int dir = (ux!=px) ? 0 : ((uy!=py) ? 1 : 2);
        const int sh[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for (int k=0;k<6;k++) {
            if ((dir==0&&sh[k][0])||(dir==1&&sh[k][1])||(dir==2&&sh[k][2])) continue;
            if (pt[idx(ux+sh[k][0],uy+sh[k][1],uz+sh[k][2])] == idx(px+sh[k][0],py+sh[k][1],pz+sh[k][2])) n4++;
        }
    }
    return n4 / 2;
}
// Count straight 1D lines (length L) of dimers along x, y, z
int count_lines(const Graph& g, const std::vector<int>& pt, int& lx, int& ly, int& lz) {
    int L=g.Lx;
    auto idx=[&](int x,int y,int z){ return (modp(x,L)*L+modp(y,L))*L+modp(z,L); };
    lx=ly=lz=0;
    for (int y=0;y<L;y++) for (int z=0;z<L;z++) {
        bool ok=true; for (int x=0;x<L;x++) { int w=pt[idx(x,y,z)]; if (w!=idx(x+1,y,z)&&w!=idx(x-1,y,z)){ok=false;break;} }
        if (ok) lx++;
    }
    for (int x=0;x<L;x++) for (int z=0;z<L;z++) {
        bool ok=true; for (int y=0;y<L;y++) { int w=pt[idx(x,y,z)]; if (w!=idx(x,y+1,z)&&w!=idx(x,y-1,z)){ok=false;break;} }
        if (ok) ly++;
    }
    for (int x=0;x<L;x++) for (int y=0;y<L;y++) {
        bool ok=true; for (int z=0;z<L;z++) { int w=pt[idx(x,y,z)]; if (w!=idx(x,y,z+1)&&w!=idx(x,y,z-1)){ok=false;break;} }
        if (ok) lz++;
    }
    return lx+ly+lz;
}

// Fast 4-cycle and 6-cycle finder (only contractible)
struct Cyc { int len; int v[6]; };
void find_c6(const Graph& g, const std::vector<int>& pt, std::vector<Cyc>& out) {
    out.clear();
    for (int st=0; st<g.V; st++) {
        int p0=pt[st]; if (p0<st) continue;
        int dx0=0,dy0=0,dz0=0;
        for (size_t q=0;q<g.adj[st].size();q++) if (g.adj[st][q]==p0){dx0=g.step[st][q][0];dy0=g.step[st][q][1];dz0=g.step[st][q][2];break;}
        for (size_t i1=0;i1<g.adj[p0].size();i1++){
            int n1=g.adj[p0][i1]; if (n1==st) continue;
            int p1=pt[n1]; if (p1==st||p1==p0||p1==n1||n1<st||p1<st) continue;
            int dx1=dx0+g.step[p0][i1][0], dy1=dy0+g.step[p0][i1][1], dz1=dz0+g.step[p0][i1][2];
            int d1x=0,d1y=0,d1z=0;
            for (size_t q=0;q<g.adj[n1].size();q++) if (g.adj[n1][q]==p1){d1x=g.step[n1][q][0];d1y=g.step[n1][q][1];d1z=g.step[n1][q][2];break;}
            for (size_t i2=0;i2<g.adj[p1].size();i2++){
                int n2=g.adj[p1][i2];
                if (n2==st) {
                    if (dx1+d1x+g.step[p1][i2][0]==0 && dy1+d1y+g.step[p1][i2][1]==0 && dz1+d1z+g.step[p1][i2][2]==0)
                        out.push_back({4,{st,p0,n1,p1,0,0}});
                } else if (n2!=p0&&n2!=n1&&n2>st) {
                    int p2=pt[n2]; if (p2==st||p2==p0||p2==n1||p2==p1||p2<st) continue;
                    int dx2=dx1+d1x+g.step[p1][i2][0], dy2=dy1+d1y+g.step[p1][i2][1], dz2=dz1+d1z+g.step[p1][i2][2];
                    int d2x=0,d2y=0,d2z=0;
                    for (size_t q=0;q<g.adj[n2].size();q++) if (g.adj[n2][q]==p2){d2x=g.step[n2][q][0];d2y=g.step[n2][q][1];d2z=g.step[n2][q][2];break;}
                    for (size_t i3=0;i3<g.adj[p2].size();i3++) if (g.adj[p2][i3]==st) {
                        if (dx2+d2x+g.step[p2][i3][0]==0 && dy2+d2y+g.step[p2][i3][1]==0 && dz2+d2z+g.step[p2][i3][2]==0)
                            out.push_back({6,{st,p0,n1,p1,n2,p2}});
                    }
                }
            }
        }
    }
}
void apply_cyc(std::vector<int>& pt, const Cyc& c){ for(int i=0;i<c.len;i+=2){int a=c.v[i+1],b=c.v[(i+2)%c.len];pt[a]=b;pt[b]=a;} }
void revert_cyc(std::vector<int>& pt, const Cyc& c){ for(int i=0;i<c.len;i+=2){int a=c.v[i],b=c.v[i+1];pt[a]=b;pt[b]=a;} }

int main() {
    // 1. Check 4x4x4 frozen4 max number of straight 1D lines & search 6x6x6 for frozen4 with lines or z-dimers!
    Graph g4 = make_cubic(4,4,4);
    std::vector<int> init(g4.V, -1);
    auto idx4=[&](int x,int y,int z){ return (x*4+y)*4+z; };
    for (int x=0;x<4;x++) for (int y=0;y<4;y++) for (int z=0;z<4;z+=2) { init[idx4(x,y,z)]=idx4(x,y,z+1); init[idx4(x,y,z+1)]=idx4(x,y,z); }
    std::mt19937 rng(99);
    std::vector<Cyc> cycs;
    int max_lines = 0;
    std::map<std::array<int,3>, int> line_hist;
    for (int rs=0; rs<500; rs++) {
        auto pt = init;
        for (int t=0; t<200; t++) { find_c6(g4, pt, cycs); if (cycs.empty()) break; apply_cyc(pt, cycs[rng()%cycs.size()]); }
        int cur = count_c4(g4, pt);
        for (int step=0; step<600; step++) {
            if (cur == 0) {
                int lx,ly,lz; int tot=count_lines(g4, pt, lx, ly, lz);
                std::array<int,3> arr{lx,ly,lz}; std::sort(arr.rbegin(), arr.rend());
                line_hist[arr]++;
                if (tot > max_lines) {
                    max_lines = tot;
                    std::cout << "NEW MAX LINES on 4x4x4: tot="<<tot<<" ("<<lx<<","<<ly<<","<<lz<<")\n";
                }
                break;
            }
            find_c6(g4, pt, cycs); if (cycs.empty()) break;
            auto c = cycs[rng()%cycs.size()]; apply_cyc(pt, c);
            int nc = count_c4(g4, pt);
            if (nc <= cur || (rng()%1000 < 35)) cur = nc;
            else revert_cyc(pt, c);
        }
    }
    std::cout << "4x4x4 frozen4 sorted (lx,ly,lz) histogram:\n";
    for (auto& [k, c] : line_hist) std::cout << "  ("<<k[0]<<","<<k[1]<<","<<k[2]<<"): "<<c<<"\n";

    // 2. Quick search on 4x4x4 with a SINGLE random fixed layer/box check for frozen6:
    // Actually try a 6x6x6 random SA minimizing c4 + c6, starting from mixed (x,y,z) dimers!
    Graph g6 = make_cubic(6,6,6);
    std::vector<int> init6(g6.V, -1);
    auto idx6=[&](int x,int y,int z){ return (modp(x,6)*6+modp(y,6))*6+modp(z,6); };
    for (int z=0;z<6;z++) {
        for (int x=0;x<6;x++) for (int y=0;y<6;y++) if ((x+y)%2==0) {
            int a=idx6(x,y,z), b=(z%2==0)?idx6(x+1,y,z):idx6(x,y+1,z);
            init6[a]=b; init6[b]=a;
        }
    }
    // Perturb with 300 6-cycle flips and check? Wait, init6 has NO 6-cycles!
    // Start with z-dimers instead:
    for (int x=0;x<6;x++) for (int y=0;y<6;y++) for (int z=0;z<6;z+=2) {
        init6[idx6(x,y,z)]=idx6(x,y,z+1); init6[idx6(x,y,z+1)]=idx6(x,y,z);
    }
    int best_c46 = 1e9, best_nz = 0;
    for (int rs=0; rs<30; rs++) {
        auto pt = init6;
        for (int t=0; t<400; t++) { find_c6(g6, pt, cycs); if (cycs.empty()) break; apply_cyc(pt, cycs[rng()%cycs.size()]); }
        find_c6(g6, pt, cycs);
        int cur = (int)cycs.size();
        for (int step=0; step<400; step++) {
            if (cur < best_c46) {
                best_c46 = cur;
                int nz=0; for (int u=0;u<g6.V;u++) if (pt[u]>u && (std::abs(u-pt[u])==1||std::abs(u-pt[u])==5)) nz++;
                best_nz = nz;
            }
            if (cur == 0) break;
            auto c = cycs[rng()%cycs.size()]; apply_cyc(pt, c);
            std::vector<Cyc> c2; find_c6(g6, pt, c2);
            int nc = (int)c2.size();
            if (nc <= cur || (rng()%1000 < 20)) { cur = nc; cycs = std::move(c2); }
            else revert_cyc(pt, c);
        }
    }
    std::cout << "6x6x6 SA frozen6 (from z-dimers): best_c46=" << best_c46 << " nz=" << best_nz << "\n";

    // 3. Also test: on 4x4x4, build_L2_family has 4 X-lines (line_hist = (4,0,0)),
    // Check if there exists a 6-periodic or 4-periodic family of 3D frozen4 with (12,0,0)? Wait we'll see line_hist!
    return 0;
}
