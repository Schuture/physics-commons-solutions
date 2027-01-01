// Ultra-fast 1-thread exact modular-arithmetic 3-loop 4-pt N=4 SYM x (YM + {0,1} F^3) evaluator.
// Bit-for-bit identical to run3l_opt.cpp / run3l.cpp.

#include <bits/stdc++.h>
using namespace std;

using u64 = uint64_t;
using i64 = int64_t;
using u128 = __uint128_t;
using clk = std::chrono::steady_clock;
inline double sec(clk::time_point a, clk::time_point b){ return std::chrono::duration<double>(b-a).count(); }

static const u64 MOD = 2305843009213693951ULL; // 2^61 - 1
inline u64 addm(u64 a, u64 b) { u64 c = a + b; return c >= MOD ? c - MOD : c; }
inline u64 subm(u64 a, u64 b) { return a >= b ? a - b : a + MOD - b; }
inline u64 mulm(u64 a, u64 b) {
    u128 p = (u128)a * b;
    u64 r = (u64)(p & MOD) + (u64)(p >> 61);
    return r >= MOD ? r - MOD : r;
}
inline u64 powm(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
inline u64 invm(u64 a) { return powm(a, MOD - 2); }
inline u64 norm_i64(i64 x) { x %= (i64)MOD; if (x < 0) x += (i64)MOD; return (u64)x; }

inline uint64_t hash_u64_arr(const void* ptr, size_t nwords) {
    const uint64_t* w = reinterpret_cast<const uint64_t*>(ptr);
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ (nwords * 0x517cc1b727220a95ULL);
    for (size_t i = 0; i < nwords; ++i) {
        h ^= w[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0xbf58476d1ce4e5b9ULL;
    }
    return h ^ (h >> 31);
}

inline uint64_t mix_bytes(const void* ptr, size_t len) {
    const uint8_t* p = reinterpret_cast<const uint8_t*>(ptr);
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ (len * 0x517cc1b727220a95ULL);
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        uint64_t w; memcpy(&w, p + i, 8);
        h ^= w + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0xbf58476d1ce4e5b9ULL;
    }
    if (i < len) {
        uint64_t w = 0; memcpy(&w, p + i, len - i);
        h ^= w; h *= 0x94d049bb133111ebULL;
    }
    return h ^ (h >> 31);
}

template <typename K, typename H>
struct FlatMap {
    vector<K> keys;
    vector<u64> vals;
    vector<uint8_t> used;
    vector<uint32_t> active;
    size_t sz = 0, mask = 0;
    void init(size_t cap = 64) {
        size_t n = 16; while (n < cap * 2) n <<= 1;
        keys.resize(n); vals.resize(n); used.assign(n, 0); active.clear(); sz = 0; mask = n - 1;
    }
    void clear() {
        for (uint32_t idx : active) used[idx] = 0;
        active.clear(); sz = 0;
    }
    void grow() {
        vector<K> ok; vector<u64> ov; vector<uint32_t> oa;
        ok.swap(keys); ov.swap(vals); oa.swap(active);
        size_t n = ok.size() * 2;
        keys.resize(n); vals.resize(n); used.assign(n, 0); active.clear(); sz = 0; mask = n - 1;
        for (uint32_t i : oa) if (ov[i]) add(ok[i], ov[i]);
    }
    inline void add(const K& k, u64 v) {
        if (!v) return;
        if (used.empty()) init(64);
        if ((sz + 1) * 10 >= used.size() * 7) grow();
        size_t idx = H{}(k) & mask;
        while (used[idx]) {
            if (keys[idx] == k) { vals[idx] = addm(vals[idx], v); return; }
            idx = (idx + 1) & mask;
        }
        used[idx] = 1; keys[idx] = k; vals[idx] = v; active.push_back((uint32_t)idx); sz++;
    }
    void swap_with(FlatMap& o) {
        keys.swap(o.keys); vals.swap(o.vals); used.swap(o.used); active.swap(o.active);
        swap(sz, o.sz); swap(mask, o.mask);
    }
};

// 1. Exact modular 4D split-signature (+,+,-,-) spinor helicity
struct Kin {
    u64 k[4][4], e[4][4], V[8][4], dot[8][8];
    u64 s, t, u, pref_mmpp, A4_f3_mppp_ref, A4_f3_pppp_ref, A4_tree_pt;
    u64 ang[4][4], sq[4][4];
};
inline u64 dot4s(const u64 a[4], const u64 b[4]) {
    u64 r = mulm(a[0], b[0]); r = subm(r, mulm(a[1], b[1]));
    r = addm(r, mulm(a[2], b[2])); r = subm(r, mulm(a[3], b[3])); return r;
}
inline void mat_to_vec_s(u64 p00, u64 p01, u64 p10, u64 p11, u64 out[4]) {
    u64 inv2 = invm(2);
    out[0]=mulm(addm(p00,p11),inv2); out[1]=mulm(addm(p01,p10),inv2);
    out[2]=mulm(subm(p01,p10),inv2); out[3]=mulm(subm(p00,p11),inv2);
}
Kin make_kin(uint64_t seed, const string& hel, const int refs[4]) {
    mt19937_64 rng(seed * 0x9e3779b97f4a7c15ULL + 1234567ULL);
    auto rmod = [&]() -> u64 { return (rng() % 1000) + 1; };
    Kin K;
    while (true) {
        u64 l[4][2], lt[4][2];
        for (int i=0;i<4;++i){l[i][0]=rmod();l[i][1]=rmod();}
        lt[0][0]=rmod();lt[0][1]=rmod();lt[1][0]=rmod();lt[1][1]=rmod();
        u64 det = subm(mulm(l[2][0],l[3][1]),mulm(l[2][1],l[3][0]));
        if (!det) continue; u64 idet = invm(det);
        for (int b=0;b<2;++b) {
            u64 r0=subm(0,addm(mulm(l[0][0],lt[0][b]),mulm(l[1][0],lt[1][b])));
            u64 r1=subm(0,addm(mulm(l[0][1],lt[0][b]),mulm(l[1][1],lt[1][b])));
            lt[2][b]=mulm(subm(mulm(l[3][1],r0),mulm(l[3][0],r1)),idet);
            lt[3][b]=mulm(subm(mulm(l[2][0],r1),mulm(l[2][1],r0)),idet);
        }
        bool ok=true;
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
            K.ang[i][j]=subm(mulm(l[i][0],l[j][1]),mulm(l[i][1],l[j][0]));
            K.sq[i][j]=subm(mulm(lt[i][1],lt[j][0]),mulm(lt[i][0],lt[j][1]));
            if (i!=j && (!K.ang[i][j]||!K.sq[i][j])) ok=false;
        }
        if (!ok) continue;
        for (int i=0;i<4;++i) mat_to_vec_s(mulm(l[i][0],lt[i][0]),mulm(l[i][0],lt[i][1]),mulm(l[i][1],lt[i][0]),mulm(l[i][1],lt[i][1]),K.k[i]);
        for (int i=0;i<4;++i) {
            int q=refs[i]; u64 v[4];
            if (hel[i]=='-') {
                mat_to_vec_s(mulm(l[i][0],lt[q][0]),mulm(l[i][0],lt[q][1]),mulm(l[i][1],lt[q][0]),mulm(l[i][1],lt[q][1]),v);
                u64 sc=invm(K.sq[q][i]); for(int m=0;m<4;++m) K.e[i][m]=mulm(v[m],sc);
            } else {
                mat_to_vec_s(mulm(l[q][0],lt[i][0]),mulm(l[q][0],lt[i][1]),mulm(l[q][1],lt[i][0]),mulm(l[q][1],lt[i][1]),v);
                u64 sc=subm(0,invm(K.ang[q][i])); for(int m=0;m<4;++m) K.e[i][m]=mulm(v[m],sc);
            }
            assert(dot4s(K.e[i],K.k[i])==0 && dot4s(K.e[i],K.k[q])==0);
        }
        u64 k01[4],k12[4],k02[4];
        for(int m=0;m<4;++m){k01[m]=addm(K.k[0][m],K.k[1][m]);k12[m]=addm(K.k[1][m],K.k[2][m]);k02[m]=addm(K.k[0][m],K.k[2][m]);}
        K.s=dot4s(k01,k01); K.t=dot4s(k12,k12); K.u=dot4s(k02,k02);
        if (!K.s||!K.t||!K.u) continue;
        for(int i=0;i<4;++i) for(int m=0;m<4;++m){K.V[i][m]=K.k[i][m];K.V[4+i][m]=K.e[i][m];}
        for(int i=0;i<8;++i) for(int j=0;j<8;++j) K.dot[i][j]=dot4s(K.V[i],K.V[j]);
        K.pref_mmpp=mulm(mulm(K.ang[0][1],K.ang[0][1]),mulm(K.sq[2][3],K.sq[2][3]));
        u64 cyc=mulm(mulm(K.ang[0][1],K.ang[1][2]),mulm(K.ang[2][3],K.ang[3][0]));
        K.A4_tree_pt=mulm(powm(K.ang[0][1],4),invm(cyc));
        u64 tsq=mulm(mulm(K.sq[1][2],K.sq[2][3]),K.sq[3][1]);
        K.A4_f3_mppp_ref=mulm(mulm(tsq,tsq),invm(mulm(mulm(K.sq[0][1],K.sq[1][2]),mulm(K.sq[2][3],K.sq[3][0]))));
        K.A4_f3_pppp_ref=mulm(mulm(mulm(K.s,K.t),K.u),invm(cyc));
        break;
    }
    return K;
}

// 2. Graph, diagrams, perms
struct Mom6 { int8_t p[3], k[3]; };
struct V3Diag { int h[3]; };
struct V4Diag { int e, h[4]; };
struct GHDiag { int hin, hout, g; };
struct F3Diag { int kind; vector<int> es, args; };
struct Diag { int sign; vector<V3Diag> v3; vector<V4Diag> v4; vector<GHDiag> gh; bool has_f3; F3Diag f3; };
struct Graph3L { char name; int int_S, tot_S; Mom6 em[15]; int k4_idx[15]; vector<Diag> diags[2]; vector<array<int,4>> perms; };

vector<Graph3L> load_graphs_and_perms(const string& gpath, const string& ppath) {
    ifstream fin(gpath); assert(fin.good());
    string tok; int ng; fin >> tok >> ng; assert(tok=="GRAPHS" && ng==12);
    vector<Graph3L> gs(ng);
    for (int gi=0; gi<ng; ++gi) {
        Graph3L& g = gs[gi]; string nm; fin >> tok >> nm >> g.int_S >> g.tot_S; g.name=nm[0];
        for (int i=0;i<10;++i){int e,k4,a,b,c,d,f,h;fin>>tok>>e>>k4>>a>>b>>c>>d>>f>>h;g.k4_idx[e]=k4;g.em[e]={{(int8_t)a,(int8_t)b,(int8_t)c},{(int8_t)d,(int8_t)f,(int8_t)h}};}
        for (int nf=0;nf<2;++nf){
            int nfr,nd; fin>>tok>>nfr>>nd; g.diags[nf].resize(nd);
            for(int di=0;di<nd;++di){
                Diag&dr=g.diags[nf][di]; int nv3,nv4,ngh,hf3; fin>>tok>>dr.sign>>nv3>>nv4>>ngh>>hf3;
                dr.v3.resize(nv3);for(int i=0;i<nv3;++i)fin>>tok>>dr.v3[i].h[0]>>dr.v3[i].h[1]>>dr.v3[i].h[2];
                dr.v4.resize(nv4);for(int i=0;i<nv4;++i)fin>>tok>>dr.v4[i].e>>dr.v4[i].h[0]>>dr.v4[i].h[1]>>dr.v4[i].h[2]>>dr.v4[i].h[3];
                dr.gh.resize(ngh);for(int i=0;i<ngh;++i)fin>>tok>>dr.gh[i].hin>>dr.gh[i].hout>>dr.gh[i].g;
                dr.has_f3=(hf3==1);
                if(dr.has_f3){string fk;int ne,na;fin>>tok>>fk>>ne;dr.f3.kind=fk[1]-'0';dr.f3.es.resize(ne);for(int i=0;i<ne;++i)fin>>dr.f3.es[i];fin>>na;dr.f3.args.resize(na);for(int i=0;i<na;++i)fin>>dr.f3.args[i];}
            }
        }
    }
    ifstream pin(ppath); assert(pin.good());
    for(int gi=0;gi<ng;++gi){string nm;int is_,nr;pin>>nm>>is_>>nr;assert(nm[0]==gs[gi].name&&is_==gs[gi].int_S);gs[gi].perms.resize(nr);for(int i=0;i<nr;++i)for(int j=0;j<4;++j)pin>>gs[gi].perms[i][j];}
    return gs;
}

// 3. K4 symmetry + T2 + sector-aware 3-loop IBP
struct Idx { int8_t a[6]; bool operator==(const Idx&o)const{return !memcmp(a,o.a,6);} bool operator<(const Idx&o)const{return memcmp(a,o.a,6)<0;} };
struct IdxHash { size_t operator()(const Idx&x)const{uint64_t h=0;for(int i=0;i<6;++i)h=(h<<8)|(uint8_t)(x.a[i]+64);return (h*0xbf58476d1ce4e5b9ULL)^(h>>30);} };
static int PERMS[24][6];
static const int QMAT[6][3]={{1,0,0},{0,1,0},{0,0,1},{1,-1,0},{0,1,-1},{-1,0,1}};
static int DOT_PM[3][3][7], Q_DOT_P[6][3][7];
void init_ibp_tables(){
    int ev[6][2]={{0,1},{0,2},{0,3},{1,2},{2,3},{3,1}};
    auto eo=[&](int u,int v){if(u>v)swap(u,v);for(int i=0;i<6;++i)if(min(ev[i][0],ev[i][1])==u&&max(ev[i][0],ev[i][1])==v)return i;return -1;};
    int p[4]={0,1,2,3},k=0;do{for(int i=0;i<6;++i)PERMS[k][i]=eo(p[ev[i][0]],p[ev[i][1]]);++k;}while(next_permutation(p,p+4));
    memset(DOT_PM,0,sizeof(DOT_PM));DOT_PM[0][0][0]=2;DOT_PM[0][0][6]=-2;DOT_PM[1][1][1]=2;DOT_PM[1][1][6]=-2;DOT_PM[2][2][2]=2;DOT_PM[2][2][6]=-2;
    auto ss=[&](int i,int j,int kd){DOT_PM[i][j][i]=1;DOT_PM[i][j][j]=1;DOT_PM[i][j][kd]=-1;DOT_PM[i][j][6]=-1;for(int t=0;t<7;++t)DOT_PM[j][i][t]=DOT_PM[i][j][t];};
    ss(0,1,3);ss(1,2,4);ss(2,0,5);memset(Q_DOT_P,0,sizeof(Q_DOT_P));
    for(int j=0;j<6;++j)for(int m=0;m<3;++m)for(int t=0;t<7;++t)for(int i=0;i<3;++i)Q_DOT_P[j][m][t]+=QMAT[j][i]*DOT_PM[i][m][t];
}
inline Idx canon_k4(const Idx&x){Idx b=x;for(int k=1;k<24;++k){Idx y;for(int i=0;i<6;++i)y.a[PERMS[k][i]]=x.a[i];if(y<b)b=y;}return b;}
inline bool is_scaleless_k4(const Idx&x){
    int rows[6][3],nr=0;for(int i=0;i<6;++i)if(x.a[i]>0){rows[nr][0]=QMAT[i][0];rows[nr][1]=QMAT[i][1];rows[nr][2]=QMAT[i][2];++nr;}
    if(nr<3)return true;int r=0;
    for(int c=0;c<3&&r<nr;++c){int piv=-1;for(int i=r;i<nr;++i)if(rows[i][c]){piv=i;break;}if(piv==-1)continue;if(piv!=r)for(int j=c;j<3;++j)swap(rows[r][j],rows[piv][j]);for(int i=r+1;i<nr;++i)if(rows[i][c]){int f1=rows[r][c],f2=rows[i][c];for(int j=c;j<3;++j)rows[i][j]=rows[i][j]*f1-rows[r][j]*f2;}++r;}
    return r<3;
}
inline int pos_mask_of(const Idx&x){int m=0;for(int i=0;i<6;++i)if(x.a[i]>0)m|=(1<<i);return m;}
inline int canon_pos_mask(int mask){int b=mask;for(int k=1;k<24;++k){int nm=0;for(int i=0;i<6;++i)if((mask>>i)&1)nm|=(1<<PERMS[k][i]);if(nm<b)b=nm;}return b;}
inline u64 V_ratio(int a,u64 D_mod){u64 hD=mulm(D_mod,invm(2)),r=1;for(int k=0;k<=a-2;++k)r=mulm(r,mulm(subm(norm_i64(k+1),hD),invm(k+1)));return r;}
struct T2Res{u64 v1sq,t111;};
map<array<int,3>,T2Res> build_T2_table(u64 D_mod,int max_sum=24){
    auto c3=[](int a,int b,int c){if(a<b)swap(a,b);if(b<c)swap(b,c);if(a<b)swap(a,b);return array<int,3>{a,b,c};};
    vector<array<int,3>> idx2t; map<array<int,3>,int> t2idx;
    auto gid=[&](array<int,3>t){auto it=t2idx.find(t);if(it!=t2idx.end())return it->second;int id=idx2t.size();t2idx[t]=id;idx2t.push_back(t);return id;};
    auto kl=[&](int i,int j){auto&x=idx2t[i];auto&y=idx2t[j];int nx=(x[0]>0)+(x[1]>0)+(x[2]>0),ny=(y[0]>0)+(y[1]>0)+(y[2]>0);if(nx!=ny)return nx<ny;int sx=x[0]+x[1]+x[2],sy=y[0]+y[1]+y[2];if(sx!=sy)return sx<sy;return x<y;};
    int idV=gid({1,1,0}),idT=gid({1,1,1}); unordered_map<int,vector<pair<int,u64>>> pivs;
    auto red=[&](unordered_map<int,u64>&eq){auto cmp=[&](int a,int b){return kl(a,b);};priority_queue<int,vector<int>,decltype(cmp)>pq(cmp);for(auto&kv:eq)pq.push(kv.first);while(!pq.empty()){int col=pq.top();pq.pop();auto ie=eq.find(col);if(ie==eq.end()||!ie->second)continue;auto ip=pivs.find(col);if(ip==pivs.end()){u64 iv=invm(ie->second);vector<pair<int,u64>>pr;for(auto&kv:eq)if(kv.second)pr.push_back({kv.first,mulm(kv.second,iv)});pivs[col]=move(pr);return;}u64 f=ie->second;eq.erase(ie);for(auto&[c2,v2]:ip->second)if(c2!=col){u64 nv=subm(eq[c2],mulm(f,v2));if(!nv)eq.erase(c2);else{eq[c2]=nv;pq.push(c2);}}}};
    for(int a=1;a<=max_sum;++a)for(int b=1;b<=min(a,max_sum-a);++b)if(a!=1||b!=1){unordered_map<int,u64>eq;eq[gid({a,b,0})]=1;eq[idV]=subm(0,mulm(V_ratio(a,D_mod),V_ratio(b,D_mod)));red(eq);}
    for(int s=3;s<=max_sum-1;++s)for(int a=1;a<=s-2;++a)for(int b=1;b<=min(a,s-a-1);++b){int c=s-a-b;if(c<1||c>b)continue;int ps[3][3]={{a,b,c},{b,a,c},{c,a,b}};for(int pi=0;pi<3;++pi){int A=ps[pi][0],B=ps[pi][1],C=ps[pi][2];auto at=[&](unordered_map<int,u64>&eq,int x,int y,int z,i64 cf){if(!cf||(x>0)+(y>0)+(z>0)<2)return;int id=gid(c3(x,y,z));u64 nv=addm(eq[id],norm_i64(cf));if(!nv)eq.erase(id);else eq[id]=nv;};
        {unordered_map<int,u64>eq;eq[gid(c3(A,B,C))]=D_mod;at(eq,A,B,C,-2*A);at(eq,A+1,B,C,2*A);at(eq,A-1,B,C+1,-C);at(eq,A,B,C,-C);at(eq,A,B-1,C+1,C);at(eq,A,B,C+1,C);red(eq);}
        {unordered_map<int,u64>eq;at(eq,A,B,C,-A);at(eq,A+1,B-1,C,-A);at(eq,A+1,B,C-1,A);at(eq,A+1,B,C,A);at(eq,A-1,B,C+1,-C);at(eq,A,B-1,C+1,C);at(eq,A,B,C,C);at(eq,A,B,C+1,-C);red(eq);}}}
    vector<int> pcols;for(auto&kv:pivs)pcols.push_back(kv.first);sort(pcols.begin(),pcols.end(),kl);
    for(int col:pcols){unordered_map<int,u64>acc;for(auto&[c2,v2]:pivs[col])if(c2!=col){auto ip=pivs.find(c2);if(ip==pivs.end()){u64 nv=addm(acc[c2],v2);if(!nv)acc.erase(c2);else acc[c2]=nv;}else for(auto&[c3v,v3]:ip->second)if(c3v!=c2){u64 nv=subm(acc[c3v],mulm(v2,v3));if(!nv)acc.erase(c3v);else acc[c3v]=nv;}}vector<pair<int,u64>>nr;nr.push_back({col,1});for(auto&kv:acc)nr.push_back(kv);pivs[col]=move(nr);}
    map<array<int,3>,T2Res> res;res[{1,1,0}]={1,0};res[{1,1,1}]={0,1};
    for(auto&[col,row]:pivs){T2Res r{0,0};for(auto&[c2,v2]:row)if(c2!=col){if(c2==idV)r.v1sq=subm(0,v2);else if(c2==idT)r.t111=subm(0,v2);}res[idx2t[col]]=r;}
    return res;
}
inline bool eval_factorized(const Idx&x,u64 D_mod,const map<array<int,3>,T2Res>&t2,array<u64,5>&out){
    out.fill(0);int pe[6],np=0;for(int i=0;i<6;++i){if(x.a[i]<0)return false;if(x.a[i]>0)pe[np++]=i;}
    if(np==3){out[0]=mulm(mulm(V_ratio(x.a[pe[0]],D_mod),V_ratio(x.a[pe[1]],D_mod)),V_ratio(x.a[pe[2]],D_mod));return true;}
    if(np==4){for(int r=0;r<4;++r){int m=0,rr[3][3],ts[3];for(int i=0;i<4;++i)if(i!=r){rr[m][0]=QMAT[pe[i]][0];rr[m][1]=QMAT[pe[i]][1];rr[m][2]=QMAT[pe[i]][2];ts[m]=x.a[pe[i]];++m;}
        int det=rr[0][0]*(rr[1][1]*rr[2][2]-rr[1][2]*rr[2][1])-rr[0][1]*(rr[1][0]*rr[2][2]-rr[1][2]*rr[2][0])+rr[0][2]*(rr[1][0]*rr[2][1]-rr[1][1]*rr[2][0]);
        if(!det){if(ts[0]<ts[1])swap(ts[0],ts[1]);if(ts[1]<ts[2])swap(ts[1],ts[2]);if(ts[0]<ts[1])swap(ts[0],ts[1]);auto it=t2.find({ts[0],ts[1],ts[2]});if(it==t2.end())return false;u64 vr=V_ratio(x.a[pe[r]],D_mod);out[0]=mulm(vr,it->second.v1sq);out[1]=mulm(vr,it->second.t111);return true;}}}
    return false;
}
struct IBPKey{int npos,sneg,sum_pos,rsum,sec;Idx idx;bool operator<(const IBPKey&o)const{if(npos!=o.npos)return npos<o.npos;if(sneg!=o.sneg)return sneg<o.sneg;if(sum_pos!=o.sum_pos)return sum_pos<o.sum_pos;if(rsum!=o.rsum)return rsum<o.rsum;if(sec!=o.sec)return sec<o.sec;return idx<o.idx;}};
inline IBPKey make_ibp_key(const Idx&x){int np=0,sn=0,sp=0,rs=0,sc=0;for(int i=0;i<6;++i){if(x.a[i]>0){np++;sp+=x.a[i];rs+=x.a[i]-1;sc|=(1<<i);}else if(x.a[i]<0)sn+=-x.a[i];}return{np,sn,sp,rs,sc,x};}
void build_ibp_eq(const Idx&seed,int l,int m,u64 D_mod,unordered_map<Idx,u64,IdxHash>&out){
    out.clear();auto at=[&](const Idx&ix,u64 cf){if(!cf||is_scaleless_k4(ix))return;Idx c=canon_k4(ix);u64&d=out[c];d=addm(d,cf);if(!d)out.erase(c);};
    if(l==m)at(seed,D_mod);
    for(int j=0;j<6;++j){int aj=seed.a[j],cjl=QMAT[j][l];if(!aj||!cjl)continue;i64 pr=-(i64)aj*cjl;
        for(int k=0;k<6;++k){int ck=Q_DOT_P[j][m][k];if(!ck)continue;Idx y=seed;y.a[j]=(int8_t)(aj+1);y.a[k]=(int8_t)(y.a[k]-1);at(y,norm_i64(pr*ck));}
        int c6=Q_DOT_P[j][m][6];if(c6){Idx y=seed;y.a[j]=(int8_t)(aj+1);at(y,norm_i64(pr*c6));}}
}
struct IBPTable {
    u64 D_mod; map<array<int,3>,T2Res> t2; unordered_map<Idx,int,IdxHash> idx2id;
    vector<Idx> id2idx; vector<IBPKey> id2key; int mids[5]; unordered_map<int,vector<pair<int,u64>>> pivots;
    void build(const unordered_set<Idx,IdxHash>&queries,u64 D_m,int extra_sp=0,bool verbose=false){
        D_mod=D_m; t2=build_T2_table(D_mod,26); idx2id.clear();id2idx.clear();id2key.clear();pivots.clear();
        int max_sp_g=6; map<int,pair<int,int>> sec_b; vector<Idx> todo;
        for(const Idx&ix:queries){if(is_scaleless_k4(ix))continue;array<u64,5>fo;if(eval_factorized(ix,D_mod,t2,fo))continue;todo.push_back(ix);int sp=0,sn=0;for(int i=0;i<6;++i){if(ix.a[i]>0)sp+=ix.a[i];else sn+=-ix.a[i];}max_sp_g=max(max_sp_g,sp);int cm=canon_pos_mask(pos_mask_of(ix));auto&b=sec_b[cm];b.first=max(b.first,sp);b.second=max(b.second,sn);}
        vector<Idx> seeds; unordered_set<Idx,IdxHash> sset;
        auto add_s=[&](const Idx&x){if(is_scaleless_k4(x))return;Idx c=canon_k4(x);if(sset.insert(c).second)seeds.push_back(c);};
        int sp0=max_sp_g+extra_sp; Idx cur;
        function<void(int,int)> g0=[&](int pos,int sp){if(pos==6){add_s(cur);return;}for(int v=0;v<=sp0-sp;++v){cur.a[pos]=(int8_t)v;g0(pos+1,sp+v);}};
        g0(0,0);
        for(auto&[cm,b]:sec_b){if(!b.second)continue;vector<int>pi,zi;for(int i=0;i<6;++i){if((cm>>i)&1)pi.push_back(i);else zi.push_back(i);}int ms=b.first+extra_sp,mn=max(0,b.second-1);
            function<void(int,int)>gp=[&](int idx,int sp){if(idx==(int)pi.size()){add_s(cur);return;}int rem=(int)pi.size()-idx-1;for(int v=1;v<=ms-sp-rem;++v){cur.a[pi[idx]]=(int8_t)v;gp(idx+1,sp+v);}};
            function<void(int,int)>gz=[&](int idx,int sn){if(idx==(int)zi.size()){if(sn>0)gp(0,0);return;}for(int v=0;v<=mn-sn;++v){cur.a[zi[idx]]=(int8_t)(-v);gz(idx+1,sn+v);}};
            gz(0,0);}
        for(const Idx&c:todo){add_s(c);for(int i=0;i<6;++i)if(c.a[i]<0){Idx y=c;y.a[i]++;add_s(y);}}
        sort(seeds.begin(),seeds.end(),[](const Idx&x,const Idx&y){return make_ibp_key(x)<make_ibp_key(y);});
        if(verbose)cerr<<"  IBP seeds="<<seeds.size()<<" todo="<<todo.size()<<" sp0="<<sp0<<"\n";
        auto gid=[&](const Idx&x){auto it=idx2id.find(x);if(it!=idx2id.end())return it->second;int id=id2idx.size();idx2id[x]=id;id2idx.push_back(x);id2key.push_back(make_ibp_key(x));return id;};
        Idx M[5]={{{0,0,1,1,0,1}},{{0,0,1,1,1,1}},{{0,1,1,1,0,1}},{{0,1,1,1,1,1}},{{1,1,1,1,1,1}}};
        for(int i=0;i<5;++i)mids[i]=gid(canon_k4(M[i]));
        auto rr=[&](unordered_map<int,u64>&eq){auto cmp=[&](int a,int b){return id2key[a]<id2key[b];};priority_queue<int,vector<int>,decltype(cmp)>pq(cmp);for(auto&kv:eq)pq.push(kv.first);
            while(!pq.empty()){int col=pq.top();pq.pop();auto ie=eq.find(col);if(ie==eq.end()||!ie->second)continue;auto ip=pivots.find(col);
                if(ip==pivots.end()){u64 iv=invm(ie->second);vector<pair<int,u64>>pr;pr.reserve(eq.size());for(auto&kv:eq)if(kv.second)pr.push_back({kv.first,mulm(kv.second,iv)});pivots[col]=move(pr);return;}
                u64 f=ie->second;eq.erase(ie);for(auto&[c2,v2]:ip->second)if(c2!=col){u64 sb=mulm(f,v2);auto it2=eq.find(c2);if(it2==eq.end()){u64 nv=subm(0,sb);if(nv){eq[c2]=nv;pq.push(c2);}}else{u64 nv=subm(it2->second,sb);if(!nv)eq.erase(it2);else it2->second=nv;}}}};
        unordered_map<int,u64>eq;
        for(const Idx&sd:seeds){if(sd==canon_k4(M[0])||sd==canon_k4(M[1]))continue;array<u64,5>fo;if(eval_factorized(sd,D_mod,t2,fo)){eq.clear();eq[gid(sd)]=1;if(fo[0])eq[mids[0]]=subm(0,fo[0]);if(fo[1])eq[mids[1]]=subm(0,fo[1]);rr(eq);}}
        unordered_map<Idx,u64,IdxHash>raw;
        for(const Idx&sd:seeds)for(int l=0;l<3;++l)for(int m=0;m<3;++m){build_ibp_eq(sd,l,m,D_mod,raw);if(raw.empty())continue;eq.clear();for(auto&[ix,v]:raw)eq[gid(ix)]=v;rr(eq);}
        vector<int>pcols;pcols.reserve(pivots.size());for(auto&kv:pivots)pcols.push_back(kv.first);sort(pcols.begin(),pcols.end(),[&](int a,int b){return id2key[a]<id2key[b];});
        for(int col:pcols){unordered_map<int,u64>acc;for(auto&[c2,v2]:pivots[col])if(c2!=col){auto ip=pivots.find(c2);if(ip==pivots.end()){u64 nv=addm(acc[c2],v2);if(!nv)acc.erase(c2);else acc[c2]=nv;}else for(auto&[c3v,v3]:ip->second)if(c3v!=c2){u64 nv=subm(acc[c3v],mulm(v2,v3));if(!nv)acc.erase(c3v);else acc[c3v]=nv;}}vector<pair<int,u64>>nr;nr.push_back({col,1});for(auto&kv:acc)nr.push_back(kv);pivots[col]=move(nr);}
        if(verbose)cerr<<"  IBP done: total_int="<<id2idx.size()<<" pivots="<<pivots.size()<<"\n";
    }
    array<u64,5> eval_flat(const FlatMap<Idx,IdxHash>&mp)const{
        array<u64,5>tot{};
        for(uint32_t ci : mp.active){
            u64 cv = mp.vals[ci]; if(!cv) continue;
            const Idx& c = mp.keys[ci];
            if(is_scaleless_k4(c))continue;
            array<u64,5>fo;if(eval_factorized(c,D_mod,t2,fo)){for(int m=0;m<5;++m)tot[m]=addm(tot[m],mulm(cv,fo[m]));continue;}
            int id=idx2id.at(c);bool ism=false;for(int m=0;m<5;++m)if(id==mids[m]){tot[m]=addm(tot[m],cv);ism=true;break;}if(ism)continue;
            auto ip=pivots.find(id);if(ip==pivots.end()){cerr<<"UNREDUCED QUERY!\n";exit(2);}
            for(auto&[c2,v2]:ip->second)if(c2!=id){bool ok=false;for(int m=0;m<5;++m)if(c2==mids[m]){tot[m]=subm(tot[m],mulm(cv,v2));ok=true;break;}if(!ok){if(eval_factorized(id2idx[c2],D_mod,t2,fo)){for(int m=0;m<5;++m)tot[m]=subm(tot[m],mulm(cv,mulm(v2,fo[m])));}else{cerr<<"UNREDUCED MASTER!\n";exit(2);}}}
        }
        return tot;
    }
};

// 4. Optimized vertex contraction + per-tr dense row storage
inline Mom6 h_mom(const Graph3L&g,int h){if(h>=1&&h<=3){Mom6 m={{0,0,0},{0,0,0}};m.k[h-1]=1;return m;}if(h==4)return{{0,0,0},{-1,-1,-1}};if(h>0)return g.em[h];Mom6 m=g.em[-h];for(int i=0;i<3;++i){m.p[i]=-m.p[i];m.k[i]=-m.k[i];}return m;}
inline Mom6 m_sub(Mom6 a,Mom6 b){for(int i=0;i<3;++i){a.p[i]-=b.p[i];a.k[i]-=b.k[i];}return a;}
inline int pp_idx(int a,int b){if(a>b)swap(a,b);if(a==0&&b==0)return 0;if(a==1&&b==1)return 1;if(a==2&&b==2)return 2;if(a==0&&b==1)return 3;if(a==0&&b==2)return 4;return 5;}
inline uint8_t tok_v(int v){return (uint8_t)(1+v);}
inline uint8_t tok_p(int a){return (uint8_t)(9+a);}
inline uint8_t tok_s(int es){return (uint8_t)(12+es);}

struct alignas(8) PState{
    uint8_t slot[10],pp[6],pv[24],nds,kd,pad[6];
    bool operator==(const PState&o)const{
        const u64* a = reinterpret_cast<const u64*>(this);
        const u64* b = reinterpret_cast<const u64*>(&o);
        return ((a[0]^b[0])|(a[1]^b[1])|(a[2]^b[2])|(a[3]^b[3])|(a[4]^b[4])|(a[5]^b[5])) == 0;
    }
};
static_assert(sizeof(PState) == 48, "PState 48 bytes");
struct PSH{size_t operator()(const PState&s)const{return hash_u64_arr(&s, 6);}};

inline bool bind_tok(PState&st,u64&c,uint8_t a,uint8_t b,const u64 dotm[8][8],int max_kd){
    if(a>=12&&b>=12){int sa=a-12,sb=b-12;if(sa==sb){st.nds++;return true;}uint8_t va=st.slot[sa],vb=st.slot[sb];
        if(!va&&!vb){st.slot[sa]=b;st.slot[sb]=a;return true;}
        if(va&&!vb){st.slot[sa]=0;if(va==b){st.nds++;return true;}if(va>=12)st.slot[va-12]=0;return bind_tok(st,c,va,b,dotm,max_kd);}
        if(!va&&vb){st.slot[sb]=0;if(vb==a){st.nds++;return true;}if(vb>=12)st.slot[vb-12]=0;return bind_tok(st,c,a,vb,dotm,max_kd);}
        st.slot[sa]=0;st.slot[sb]=0;if(va==b){st.nds++;return true;}if(va>=12)st.slot[va-12]=0;if(vb>=12)st.slot[vb-12]=0;return bind_tok(st,c,va,vb,dotm,max_kd);}
    if(a>=12)swap(a,b);
    if(b>=12){int sb=b-12;uint8_t vb=st.slot[sb];if(!vb){st.slot[sb]=a;return true;}st.slot[sb]=0;if(vb>=12)st.slot[vb-12]=0;return bind_tok(st,c,a,vb,dotm,max_kd);}
    if(a<=8&&b<=8){int va=a-1,vb=b-1;u64 d=dotm[va][vb];if(!d)return false;int dkd=(va<4)+(vb<4);if(st.kd+dkd>max_kd)return false;st.kd+=(uint8_t)dkd;c=mulm(c,d);return true;}
    if(a<=8&&b>=9)swap(a,b);
    if(a>=9&&b<=8){int pa=a-9,vb=b-1;int dkd=(vb<4);if(st.kd+dkd>max_kd)return false;st.kd+=(uint8_t)dkd;st.pv[pa*8+vb]++;return true;}
    st.pp[pp_idx(a-9,b-9)]++;return true;
}

struct VAtom{u64 c;uint8_t np;pair<uint8_t,uint8_t>prs[3];};
struct SimpAtom{
    u64 c;
    uint8_t np, dkd;
    pair<uint8_t,uint8_t> prs[3];
    bool operator==(const SimpAtom&o)const{
        if(np!=o.np||dkd!=o.dkd)return false;
        for(int i=0;i<np;++i)if(prs[i]!=o.prs[i])return false;
        return true;
    }
    bool operator<(const SimpAtom&o)const{
        if(np!=o.np)return np<o.np;
        if(dkd!=o.dkd)return dkd<o.dkd;
        for(int i=0;i<np;++i)if(prs[i]!=o.prs[i])return prs[i]<o.prs[i];
        return false;
    }
};
inline vector<SimpAtom> simplify_vlist(const vector<VAtom>& raw, const u64 dotm[8][8], int max_kd) {
    vector<SimpAtom> tmp; tmp.reserve(raw.size());
    for (const auto& at : raw) {
        u64 c = at.c; if (!c) continue;
        SimpAtom sa{}; sa.np = 0; sa.dkd = 0; bool ok = true;
        for (int q = 0; q < at.np; ++q) {
            uint8_t a = at.prs[q].first, b = at.prs[q].second;
            if (a > b) swap(a, b);
            if (a <= 8 && b <= 8) {
                int va = a - 1, vb = b - 1; u64 d = dotm[va][vb];
                if (!d) { ok = false; break; }
                sa.dkd += (uint8_t)((va < 4) + (vb < 4));
                if (sa.dkd > max_kd) { ok = false; break; }
                c = mulm(c, d);
            } else {
                sa.prs[sa.np++] = {a, b};
            }
        }
        if (!ok || !c) continue;
        if (sa.np == 2 && sa.prs[1] < sa.prs[0]) swap(sa.prs[0], sa.prs[1]);
        else if (sa.np == 3) {
            if (sa.prs[1] < sa.prs[0]) swap(sa.prs[0], sa.prs[1]);
            if (sa.prs[2] < sa.prs[1]) swap(sa.prs[1], sa.prs[2]);
            if (sa.prs[1] < sa.prs[0]) swap(sa.prs[0], sa.prs[1]);
        }
        sa.c = c; tmp.push_back(sa);
    }
    if (tmp.size() <= 1) return tmp;
    sort(tmp.begin(), tmp.end());
    vector<SimpAtom> out; out.reserve(tmp.size());
    for (const auto& s : tmp) {
        if (!out.empty() && out.back() == s) {
            out.back().c = addm(out.back().c, s.c);
            if (!out.back().c) out.pop_back();
        } else out.push_back(s);
    }
    return out;
}

inline uint8_t leg_pol(int h){return (h>=1&&h<=4)?tok_v(4+h-1):tok_s(abs(h)-5);}
inline vector<pair<i64,uint8_t>> mom_atoms(const Mom6&m){vector<pair<i64,uint8_t>>r;for(int i=0;i<3;++i)if(m.p[i])r.push_back({m.p[i],tok_p(i)});for(int i=0;i<3;++i)if(m.k[i])r.push_back({m.k[i],tok_v(i)});return r;}
vector<VAtom> make_v3_ym(const Graph3L&g,const int h[3]){Mom6 m[3]={h_mom(g,h[0]),h_mom(g,h[1]),h_mom(g,h[2])};uint8_t p[3]={leg_pol(h[0]),leg_pol(h[1]),leg_pol(h[2])};vector<VAtom>out;int cyc[3][3]={{0,1,2},{1,2,0},{2,0,1}};for(int t=0;t<3;++t){int a=cyc[t][0],b=cyc[t][1],c=cyc[t][2];for(auto[cv,tok]:mom_atoms(m_sub(m[a],m[b]))){VAtom va{};va.c=norm_i64(cv);va.np=2;va.prs[0]={p[a],p[b]};va.prs[1]={tok,p[c]};out.push_back(va);}}return out;}
vector<VAtom> make_v4_ym(const int h[4]){uint8_t p[4]={leg_pol(h[0]),leg_pol(h[1]),leg_pol(h[2]),leg_pol(h[3])};VAtom a{},b{};a.c=1;a.np=2;a.prs[0]={p[0],p[2]};a.prs[1]={p[1],p[3]};b.c=subm(0,1);b.np=2;b.prs[0]={p[0],p[3]};b.prs[1]={p[1],p[2]};return{a,b};}
vector<VAtom> make_gh(const Graph3L&g,const GHDiag&gh){vector<VAtom>out;uint8_t pg=leg_pol(gh.g);for(auto[cv,tok]:mom_atoms(h_mom(g,gh.hout))){VAtom va{};va.c=norm_i64(-cv);va.np=1;va.prs[0]={tok,pg};out.push_back(va);}return out;}
struct MAtom{u64 c;uint8_t l,r;};
vector<MAtom> make_f1(const Graph3L&g,int h){uint8_t pe=leg_pol(h);vector<MAtom>out;for(auto[cv,tok]:mom_atoms(h_mom(g,h))){out.push_back({norm_i64(cv),tok,pe});out.push_back({norm_i64(-cv),pe,tok});}return out;}
vector<MAtom> make_a2(int ha,int hb){uint8_t pa=leg_pol(ha),pb=leg_pol(hb);return{{1,pa,pb},{subm(0,1),pb,pa}};}
vector<VAtom> make_tr3(const vector<MAtom>&m1,const vector<MAtom>&m2,const vector<MAtom>&m3,u64 pref){vector<VAtom>out;out.reserve(m1.size()*m2.size()*m3.size());for(auto&a:m1)for(auto&b:m2){u64 cab=mulm(pref,mulm(a.c,b.c));for(auto&c:m3){VAtom va{};va.c=mulm(cab,c.c);va.np=3;va.prs[0]={a.r,b.l};va.prs[1]={b.r,c.l};va.prs[2]={c.r,a.l};out.push_back(va);}}return out;}
vector<VAtom> make_f3(const Graph3L&g,const F3Diag&f3){u64 neg1=subm(0,1);if(f3.kind==3)return make_tr3(make_f1(g,f3.args[0]),make_f1(g,f3.args[1]),make_f1(g,f3.args[2]),1);if(f3.kind==4){auto t1=make_tr3(make_f1(g,f3.args[0]),make_f1(g,f3.args[1]),make_a2(f3.args[2],f3.args[3]),neg1);auto t2=make_tr3(make_f1(g,f3.args[2]),make_f1(g,f3.args[3]),make_a2(f3.args[0],f3.args[1]),neg1);t1.insert(t1.end(),t2.begin(),t2.end());return t1;}if(f3.kind==5)return make_tr3(make_f1(g,f3.args[0]),make_a2(f3.args[1],f3.args[2]),make_a2(f3.args[3],f3.args[4]),neg1);return make_tr3(make_a2(f3.args[0],f3.args[1]),make_a2(f3.args[2],f3.args[3]),make_a2(f3.args[4],f3.args[5]),neg1);}

struct alignas(8) NumKey{
    uint8_t pp[6],pv[24],nds,kd;
    bool operator==(const NumKey&o)const{
        const u64* a = reinterpret_cast<const u64*>(this);
        const u64* b = reinterpret_cast<const u64*>(&o);
        return ((a[0]^b[0])|(a[1]^b[1])|(a[2]^b[2])|(a[3]^b[3])) == 0;
    }
};
static_assert(sizeof(NumKey) == 32, "NumKey 32 bytes");
struct NKH{size_t operator()(const NumKey&s)const{return hash_u64_arr(&s, 4);}};

struct PolyTerm{u64 c;uint8_t pp[6],pv[24],kd;};
void mul_num_flat(FlatMap<NumKey,NKH>&mp,FlatMap<NumKey,NKH>&scratch,const vector<PolyTerm>&poly,int max_kd){
    scratch.clear();
    for(uint32_t ci : mp.active){
        u64 v = mp.vals[ci]; if(!v) continue;
        const NumKey& k = mp.keys[ci];
        for(const auto& pt : poly){
            if(k.kd + pt.kd > max_kd) continue;
            NumKey nk = k; nk.kd += pt.kd;
            for(int i=0;i<6;++i) nk.pp[i] += pt.pp[i];
            for(int i=0;i<24;++i) nk.pv[i] += pt.pv[i];
            scratch.add(nk, mulm(v, pt.c));
        }
    }
    mp.swap_with(scratch);
}
void add_poly_sc(vector<PolyTerm>&dst,const vector<PolyTerm>&src,u64 sc,uint8_t kd_add=0){
    if(!sc)return;for(auto t:src){t.c=mulm(t.c,sc);t.kd+=kd_add;if(!t.c)continue;bool mg=false;for(auto&x:dst)if(x.kd==t.kd&&!memcmp(x.pp,t.pp,6)&&!memcmp(x.pv,t.pv,24)){x.c=addm(x.c,t.c);mg=true;break;}if(!mg)dst.push_back(t);}
}
vector<PolyTerm> make_pe2(const Mom6&m,const u64 dotm[8][8]){
    vector<PolyTerm>res;
    for(int i=0;i<3;++i)if(m.p[i])for(int j=i;j<3;++j)if(m.p[j]){PolyTerm t{};t.c=norm_i64((i64)(i==j?1:2)*m.p[i]*m.p[j]);t.pp[pp_idx(i,j)]=1;add_poly_sc(res,{t},1);}
    for(int i=0;i<3;++i)if(m.p[i])for(int j=0;j<3;++j)if(m.k[j]){PolyTerm t{};t.c=norm_i64((i64)2*m.p[i]*m.k[j]);t.pv[i*8+j]=1;t.kd=1;add_poly_sc(res,{t},1);}
    u64 kk=0;for(int i=0;i<3;++i)if(m.k[i])for(int j=0;j<3;++j)if(m.k[j])kk=addm(kk,mulm(norm_i64((i64)m.k[i]*m.k[j]),dotm[i][j]));
    if(kk){PolyTerm t{};t.c=kk;t.kd=2;add_poly_sc(res,{t},1);}return res;
}
vector<PolyTerm> make_tau(int ki,const Mom6&lj,const u64 dotm[8][8]){
    vector<PolyTerm>res;for(int a=0;a<3;++a)if(lj.p[a]){PolyTerm t{};t.c=norm_i64((i64)2*lj.p[a]);t.pv[a*8+ki]=1;t.kd=1;res.push_back(t);}
    u64 kk=0;for(int b=0;b<3;++b)if(lj.k[b])kk=addm(kk,mulm(norm_i64((i64)2*lj.k[b]),dotm[ki][b]));if(kk){PolyTerm t{};t.c=kk;t.kd=2;res.push_back(t);}return res;
}
vector<PolyTerm> make_n_n4(const Graph3L&g,const u64 dotm[8][8]){
    u64 s=mulm(2,dotm[0][1]),t=mulm(2,dotm[1][2]),u=mulm(2,dotm[0][2]),i3=invm(3);vector<PolyTerm>out;
    auto pc=[&](u64 cv,uint8_t kd){if(cv){PolyTerm pt{};pt.c=cv;pt.kd=kd;add_poly_sc(out,{pt},1);}};
    if(g.name<='d'){pc(mulm(s,s),4);return out;}
    if(g.name>='j'){pc(mulm(mulm(s,subm(t,u)),i3),4);return out;}
    if(g.name<='g'){
        add_poly_sc(out,make_tau(2,g.em[5],dotm),mulm(subm(u,s),i3),2);
        add_poly_sc(out,make_tau(3,g.em[5],dotm),mulm(subm(s,t),i3),2);
        add_poly_sc(out,make_tau(1,g.em[5],dotm),mulm(subm(u,t),i3),2);
        pc(mulm(subm(mulm(s,t),mulm(s,s)),i3),4);return out;}
    if(g.name=='h'){
        add_poly_sc(out,make_tau(0,g.em[5],dotm),mulm(mulm(2,subm(s,t)),i3),2);
        add_poly_sc(out,make_tau(0,g.em[6],dotm),mulm(subm(t,s),i3),2);
        add_poly_sc(out,make_tau(0,g.em[7],dotm),mulm(subm(0,mulm(3,t)),i3),2);
        add_poly_sc(out,make_tau(1,g.em[6],dotm),mulm(addm(mulm(2,s),t),i3),2);
        add_poly_sc(out,make_tau(1,g.em[7],dotm),mulm(subm(0,addm(s,mulm(2,t))),i3),2);
        add_poly_sc(out,make_tau(2,g.em[5],dotm),mulm(mulm(2,subm(s,t)),i3),2);
        add_poly_sc(out,make_tau(2,g.em[6],dotm),mulm(addm(s,mulm(2,t)),i3),2);
        add_poly_sc(out,make_tau(2,g.em[7],dotm),mulm(subm(s,t),i3),2);
        pc(mulm(subm(mulm(s,s),mulm(s,u)),i3),4);return out;}
    add_poly_sc(out,make_tau(1,g.em[5],dotm),mulm(subm(u,s),i3),2);
    add_poly_sc(out,make_tau(1,g.em[6],dotm),mulm(subm(t,s),i3),2);
    add_poly_sc(out,make_tau(2,g.em[5],dotm),mulm(subm(t,s),i3),2);
    add_poly_sc(out,make_tau(2,g.em[6],dotm),mulm(addm(s,mulm(2,t)),i3),2);
    add_poly_sc(out,make_tau(3,g.em[5],dotm),mulm(addm(s,mulm(2,t)),i3),2);
    add_poly_sc(out,make_tau(3,g.em[6],dotm),mulm(mulm(3,t),i3),2);
    pc(mulm(addm(mulm(2,mulm(s,t)),mulm(s,s)),i3),4);return out;
}

struct CType{int c[6];};
struct PairingTable{
    int n[3],R; vector<CType>basis; vector<vector<vector<pair<uint8_t,uint8_t>>>>pairings;
    vector<vector<u64>> build_Ginv(u64 D_mod)const{
        int B=basis.size(),nt=2*R;u64 Dp[16];Dp[0]=1;for(int i=1;i<16;++i)Dp[i]=mulm(Dp[i-1],D_mod);
        vector<vector<u64>>aug(B,vector<u64>(2*B,0));
        auto cc=[&](const auto&p1,const auto&p2){uint8_t n1[16],n2[16];for(auto[a,b]:p1){n1[a]=b;n1[b]=a;}for(auto[a,b]:p2){n2[a]=b;n2[b]=a;}uint32_t vis=0;int cy=0;for(int i=0;i<nt;++i)if(!((vis>>i)&1)){cy++;int x=i;while(!((vis>>x)&1)){vis|=1u<<x;int y=n1[x];vis|=1u<<y;x=n2[y];}}return cy;};
        for(int b1=0;b1<B;++b1){const auto&p1=pairings[b1][0];for(int b2=0;b2<B;++b2){u64 s=0;for(const auto&p2:pairings[b2])s=addm(s,Dp[cc(p1,p2)]);aug[b1][b2]=s;}aug[b1][B+b1]=1;}
        for(int c=0;c<B;++c){int piv=-1;for(int r=c;r<B;++r)if(aug[r][c]){piv=r;break;}assert(piv!=-1);swap(aug[c],aug[piv]);u64 iv=invm(aug[c][c]);for(int j=0;j<2*B;++j)aug[c][j]=mulm(aug[c][j],iv);for(int r=0;r<B;++r)if(r!=c&&aug[r][c]){u64 f=aug[r][c];for(int j=0;j<2*B;++j)aug[r][j]=subm(aug[r][j],mulm(f,aug[c][j]));}}
        vector<vector<u64>>inv(B,vector<u64>(B,0));for(int i=0;i<B;++i)for(int j=0;j<B;++j)inv[i][j]=aug[i][B+j];return inv;
    }
};
inline int slot_grp(int s,const int n[3]){return s<n[0]?0:(s<n[0]+n[1]?1:2);}
void build_pairings_rec(int mask,int nt,const int n[3],vector<pair<uint8_t,uint8_t>>&cur,const map<array<int,6>,int>&c2i,vector<vector<vector<pair<uint8_t,uint8_t>>>>&out){
    if(mask==(1<<nt)-1){array<int,6>cc{};for(auto[a,b]:cur)cc[pp_idx(slot_grp(a,n),slot_grp(b,n))]++;out[c2i.at(cc)].push_back(cur);return;}
    int f=__builtin_ctz(~mask);for(int j=f+1;j<nt;++j)if(!((mask>>j)&1)){cur.push_back({(uint8_t)f,(uint8_t)j});build_pairings_rec(mask|(1<<f)|(1<<j),nt,n,cur,c2i,out);cur.pop_back();}
}
map<array<int,3>,PairingTable> g_ptable;
const PairingTable& get_ptable(int n0,int n1,int n2){
    array<int,3>key={n0,n1,n2};auto it=g_ptable.find(key);if(it!=g_ptable.end())return it->second;
    PairingTable pt;pt.n[0]=n0;pt.n[1]=n1;pt.n[2]=n2;int nt=n0+n1+n2;assert(nt%2==0&&nt<=14);pt.R=nt/2;
    map<array<int,6>,int>c2i;
    for(int c01=0;c01<=min(n0,n1);++c01)for(int c02=0;c02<=min(n0-c01,n2);++c02){if((n0-c01-c02)%2)continue;int c00=(n0-c01-c02)/2;
        for(int c12=0;c12<=min(n1-c01,n2-c02);++c12){if((n1-c01-c12)%2||(n2-c02-c12)%2)continue;int c11=(n1-c01-c12)/2,c22=(n2-c02-c12)/2;
            array<int,6>cc={c00,c11,c22,c01,c02,c12};c2i[cc]=pt.basis.size();CType ct;for(int i=0;i<6;++i)ct.c[i]=cc[i];pt.basis.push_back(ct);}}
    pt.pairings.resize(pt.basis.size());if(nt>0){vector<pair<uint8_t,uint8_t>>cur;build_pairings_rec(0,nt,pt.n,cur,c2i,pt.pairings);}
    return g_ptable.emplace(key,move(pt)).first->second;
}

struct alignas(8) APND {
    Idx a; uint8_t pp[6], nds, pad[3];
    bool operator==(const APND& o) const {
        const u64* x = reinterpret_cast<const u64*>(this);
        const u64* y = reinterpret_cast<const u64*>(&o);
        return ((x[0]^y[0]) | (x[1]^y[1])) == 0;
    }
};
static_assert(sizeof(APND) == 16, "APND 16 bytes");
struct APNDH { size_t operator()(const APND& s) const { return hash_u64_arr(&s, 2); } };

struct alignas(8) APK {
    Idx a; uint8_t pp[6], pad[4];
    bool operator==(const APK& o) const {
        const u64* x = reinterpret_cast<const u64*>(this);
        const u64* y = reinterpret_cast<const u64*>(&o);
        return ((x[0]^y[0]) | (x[1]^y[1])) == 0;
    }
};
static_assert(sizeof(APK) == 16, "APK 16 bytes");
struct APKH { size_t operator()(const APK& s) const { return hash_u64_arr(&s, 2); } };

// Dense-row FlatMap per tensor triple tr = (n0, n1, n2): maps APND -> u64[B]
struct TrBucket {
    array<int,3> tr;
    int B = 0;
    vector<APND> keys;
    vector<uint32_t> offs;
    vector<uint8_t> used;
    vector<uint32_t> active;
    vector<u64> pool;
    size_t sz = 0, mask = 0;
    void init(array<int,3> tr_, int B_, size_t cap = 64) {
        tr = tr_; B = B_;
        size_t n = 16; while (n < cap * 2) n <<= 1;
        keys.resize(n); offs.resize(n); used.assign(n, 0); active.clear(); pool.clear(); sz = 0; mask = n - 1;
    }
    void grow() {
        vector<APND> ok; vector<uint32_t> oo, oa;
        ok.swap(keys); oo.swap(offs); oa.swap(active);
        size_t n = ok.size() * 2;
        keys.resize(n); offs.resize(n); used.assign(n, 0); active.clear(); sz = 0; mask = n - 1;
        for (uint32_t i : oa) {
            size_t idx = APNDH{}(ok[i]) & mask;
            while (used[idx]) idx = (idx + 1) & mask;
            used[idx] = 1; keys[idx] = ok[i]; offs[idx] = oo[i]; active.push_back((uint32_t)idx); sz++;
        }
    }
    inline u64* get_row(const APND& k) {
        if ((sz + 1) * 10 >= used.size() * 7) grow();
        size_t idx = APNDH{}(k) & mask;
        while (used[idx]) {
            if (keys[idx] == k) return &pool[offs[idx]];
            idx = (idx + 1) & mask;
        }
        used[idx] = 1; keys[idx] = k;
        uint32_t off = (uint32_t)pool.size();
        pool.resize(off + B, 0);
        offs[idx] = off;
        active.push_back((uint32_t)idx);
        sz++;
        return &pool[off];
    }
};

struct PreDiag {
    int sign;
    vector<vector<VAtom>> ordered_verts;
    vector<int> inv_edges;
};

struct GraphEvCompact {
    vector<TrBucket> buckets; // one per occurring tr = (n0, n1, n2)
};

void accumulate_graph_ev(const Graph3L&g,const Kin&K,int nf3,int order_k,GraphEvCompact&out_ev,bool verbose=false){
    auto _tg0 = clk::now();
    double t_contract=0, t_dmap=0, t_n4=0, t_pexp=0, t_ev=0;
    u64 invS_int=invm((u64)g.int_S);
    int target_kd=(g.name>='j')?(order_k+2):order_k;
    int n4_min_kd=(g.name<='d'||g.name>='j')?4:3;
    int ym_max_kd=target_kd-n4_min_kd;
    if(ym_max_kd<0)return;

    vector<PreDiag> pdiags; pdiags.reserve(g.diags[nf3].size());
    for (const Diag& d : g.diags[nf3]) {
        PreDiag pd; pd.sign = d.sign;
        vector<pair<vector<VAtom>, uint16_t>> verts; verts.reserve(10);
        for(auto&v:d.v3)verts.push_back({make_v3_ym(g,v.h),0});
        for(auto&v:d.v4)verts.push_back({make_v4_ym(v.h),0});
        for(auto&gh:d.gh)verts.push_back({make_gh(g,gh),0});
        if(d.has_f3)verts.push_back({make_f3(g,d.f3),0});
        for(auto&vp:verts){uint16_t mk=0;for(auto&at:vp.first)for(int q=0;q<at.np;++q){if(at.prs[q].first>=12)mk|=(1<<(at.prs[q].first-12));if(at.prs[q].second>=12)mk|=(1<<(at.prs[q].second-12));}vp.second=mk;}
        vector<bool>used(verts.size(),false); uint16_t open_mk=0;
        for(size_t step=0;step<verts.size();++step){
            int best=-1,bsc=999999;
            for(size_t i=0;i<verts.size();++i)if(!used[i]){
                uint16_t nm=open_mk^verts[i].second;
                int sc=__builtin_popcount(nm)*100 + __builtin_popcount(verts[i].second&~open_mk)*10 + (int)(verts[i].first.size()>30?5:0);
                if(sc<bsc){bsc=sc;best=(int)i;}
            }
            used[best]=true; open_mk^=verts[best].second;
            pd.ordered_verts.push_back(move(verts[best].first));
        }
        for(auto&v4:d.v4) pd.inv_edges.push_back(v4.e);
        if(d.has_f3) for(int e:d.f3.es) pd.inv_edges.push_back(e);
        pdiags.push_back(move(pd));
    }

    FlatMap<PState,PSH> cur,nxt; cur.init(256); nxt.init(256);
    FlatMap<NumKey,NKH> n_ym, dmap, dscratch; n_ym.init(1024); dmap.init(256); dscratch.init(256);
    map<array<int,3>, int> tr2bid;
    out_ev.buckets.clear();
    auto get_bucket = [&](array<int,3> tr) -> int {
        auto it = tr2bid.find(tr);
        if (it != tr2bid.end()) return it->second;
        int id = (int)out_ev.buckets.size();
        tr2bid[tr] = id;
        int B = (tr[0]+tr[1]+tr[2]==0) ? 1 : (int)get_ptable(tr[0],tr[1],tr[2]).basis.size();
        out_ev.buckets.emplace_back();
        out_ev.buckets.back().init(tr, B, 64);
        return id;
    };

    for(const auto&perm:g.perms){
        u64 dotm[8][8];
        for(int i=0;i<4;++i)for(int j=0;j<4;++j){dotm[i][j]=K.dot[perm[i]][perm[j]];dotm[i][4+j]=K.dot[perm[i]][4+perm[j]];dotm[4+i][j]=K.dot[4+perm[i]][perm[j]];dotm[4+i][4+j]=K.dot[4+perm[i]][4+perm[j]];}
        vector<PolyTerm> pe2_tab[15];
        for(int e=5;e<=14;++e) pe2_tab[e] = make_pe2(g.em[e], dotm);

        n_ym.clear();
        for(const PreDiag& pd : pdiags){
            auto _t1 = clk::now();
            cur.clear(); PState empty{}; cur.add(empty, norm_i64(pd.sign));
            for(size_t step=0;step<pd.ordered_verts.size();++step){
                auto vlist = simplify_vlist(pd.ordered_verts[step], dotm, ym_max_kd);
                if (vlist.empty()) { cur.clear(); break; }
                nxt.clear();
                for(uint32_t ci : cur.active){
                    u64 cv = cur.vals[ci]; if(!cv) continue;
                    const PState& st = cur.keys[ci];
                    int rem_kd = ym_max_kd - (int)st.kd;
                    for(const auto& at : vlist){
                        if ((int)at.dkd > rem_kd) continue;
                        PState ns = st; ns.kd += at.dkd;
                        u64 dc = 1; bool ok = true;
                        for(int q=0;q<at.np;++q) if(!bind_tok(ns, dc, at.prs[q].first, at.prs[q].second, dotm, ym_max_kd)){ok=false;break;}
                        if(!ok) continue;
                        u64 nc = mulm(cv, at.c);
                        if(dc != 1) nc = mulm(nc, dc);
                        if(!nc) continue;
                        nxt.add(ns, nc);
                    }
                }
                cur.swap_with(nxt);
                if(cur.sz==0) break;
            }
            auto _t2 = clk::now(); t_contract += sec(_t1, _t2);
            if(cur.sz==0) continue;
            if (pd.inv_edges.empty()) {
                for(uint32_t ci : cur.active){
                    u64 cv = cur.vals[ci]; if(!cv) continue;
                    const PState& st = cur.keys[ci];
                    NumKey nk{}; memcpy(nk.pp,st.pp,6); memcpy(nk.pv,st.pv,24); nk.nds=st.nds; nk.kd=st.kd;
                    n_ym.add(nk, cv);
                }
            } else {
                dmap.clear();
                for(uint32_t ci : cur.active){
                    u64 cv = cur.vals[ci]; if(!cv) continue;
                    const PState& st = cur.keys[ci];
                    NumKey nk{}; memcpy(nk.pp,st.pp,6); memcpy(nk.pv,st.pv,24); nk.nds=st.nds; nk.kd=st.kd;
                    dmap.add(nk, cv);
                }
                for(int e : pd.inv_edges) mul_num_flat(dmap, dscratch, pe2_tab[e], ym_max_kd);
                for(uint32_t ci : dmap.active) if(dmap.vals[ci]) n_ym.add(dmap.keys[ci], dmap.vals[ci]);
            }
            auto _t3 = clk::now(); t_dmap += sec(_t2, _t3);
        }
        auto _t4 = clk::now();
        mul_num_flat(n_ym, dscratch, make_n_n4(g, dotm), target_kd);
        auto _t5 = clk::now(); t_n4 += sec(_t4, _t5);
        if(n_ym.sz==0) continue;
        u64 bridge_fac=invS_int; int min_kd=target_kd;
        for(uint32_t ci : n_ym.active) if(n_ym.vals[ci]) min_kd=min(min_kd,(int)n_ym.keys[ci].kd);
        int max_pkd=target_kd-min_kd;
        struct PKey{Idx a;uint8_t pv[24],kd;bool operator==(const PKey&o)const{return !memcmp(this,&o,sizeof(PKey));}};
        struct PKH{size_t operator()(const PKey&s)const{return mix_bytes(&s,sizeof(PKey));}};
        FlatMap<PKey,PKH> pexp, nxp, c2, nx;
        pexp.init(64); pexp.add(PKey{}, 1);
        for(int e=5;e<=14;++e){
            int k4=g.k4_idx[e]; const Mom6&m=g.em[e];
            if(k4==-1){u64 qq=0;for(int i=0;i<3;++i)if(m.k[i])for(int j=0;j<3;++j)if(m.k[j])qq=addm(qq,mulm(norm_i64((i64)m.k[i]*m.k[j]),dotm[i][j]));bridge_fac=mulm(bridge_fac,invm(qq));continue;}
            vector<PolyTerm>x1;
            if(m.k[0]||m.k[1]||m.k[2]){
                for(int i=0;i<3;++i)if(m.p[i])for(int j=0;j<3;++j)if(m.k[j]){PolyTerm t{};t.c=norm_i64((i64)2*m.p[i]*m.k[j]);t.pv[i*8+j]=1;t.kd=1;x1.push_back(t);}
                u64 qq=0;for(int i=0;i<3;++i)if(m.k[i])for(int j=0;j<3;++j)if(m.k[j])qq=addm(qq,mulm(norm_i64((i64)m.k[i]*m.k[j]),dotm[i][j]));if(qq){PolyTerm t{};t.c=qq;t.kd=2;x1.push_back(t);}}
            vector<pair<PKey,u64>>et;{PKey pk{};pk.a.a[k4]=1;et.push_back({pk,subm(0,1)});}
            if(!x1.empty()){
                c2.clear(); c2.add(et[0].first, et[0].second);
                for(int r=1;r<=max_pkd;++r){
                    nx.clear();
                    for(uint32_t ci : c2.active){u64 cv=c2.vals[ci];if(!cv)continue;const PKey&pk=c2.keys[ci];
                        for(auto&xt:x1){if(pk.kd+xt.kd>max_pkd)continue;PKey np=pk;np.a.a[k4]++;np.kd+=xt.kd;for(int i=0;i<24;++i)np.pv[i]+=xt.pv[i];nx.add(np,mulm(cv,xt.c));}}
                    c2.swap_with(nx);
                    if(c2.sz==0)break;
                    for(uint32_t ci : c2.active)if(c2.vals[ci])et.push_back({c2.keys[ci],c2.vals[ci]});
                }
            }
            nxp.clear();
            for(uint32_t ci : pexp.active){u64 c0=pexp.vals[ci];if(!c0)continue;const PKey&p0=pexp.keys[ci];
                for(auto&[pe,ce]:et){if(p0.kd+pe.kd>max_pkd)continue;PKey np=p0;np.kd+=pe.kd;for(int i=0;i<6;++i)np.a.a[i]+=pe.a.a[i];for(int i=0;i<24;++i)np.pv[i]+=pe.pv[i];nxp.add(np,mulm(c0,ce));}}
            pexp.swap_with(nxp);
        }
        auto _t6 = clk::now(); t_pexp += sec(_t5, _t6);

        struct alignas(8) PVK{uint8_t pv[24];bool operator==(const PVK&o)const{const u64*a=(const u64*)pv,*b=(const u64*)o.pv;return((a[0]^b[0])|(a[1]^b[1])|(a[2]^b[2]))==0;}};
        struct PVKH{size_t operator()(const PVK&s)const{return hash_u64_arr(s.pv,3);}};
        struct NYItem{uint8_t pp[6], nds; u64 nv;};
        struct PKItem{Idx a; u64 pv_c;};
        vector<unordered_map<PVK, vector<NYItem>, PVKH>> ny_grp(target_kd + 1);
        for(uint32_t ci : n_ym.active){
            u64 nv0 = n_ym.vals[ci]; if(!nv0) continue;
            const NumKey& nk = n_ym.keys[ci];
            if(nk.kd > target_kd) continue;
            PVK pvk; memcpy(pvk.pv, nk.pv, 24);
            NYItem it; memcpy(it.pp, nk.pp, 6); it.nds = nk.nds; it.nv = mulm(nv0, bridge_fac);
            ny_grp[nk.kd][pvk].push_back(it);
        }
        vector<unordered_map<PVK, vector<PKItem>, PVKH>> pk_grp(max_pkd + 1);
        for(uint32_t ci : pexp.active){
            u64 pc = pexp.vals[ci]; if(!pc) continue;
            const PKey& ppk = pexp.keys[ci];
            if(ppk.kd > max_pkd) continue;
            PVK pvk; memcpy(pvk.pv, ppk.pv, 24);
            pk_grp[ppk.kd][pvk].push_back({ppk.a, pc});
        }
        struct EvCached { int bid; vector<pair<uint8_t,u64>> vals; };
        unordered_map<PVK, EvCached, PVKH> ev_cache;
        auto get_ev=[&](const PVK& pk)->const EvCached&{
            auto it=ev_cache.find(pk);if(it!=ev_cache.end())return it->second;
            int n[3]={0,0,0};vector<int>vecs;for(int a=0;a<3;++a)for(int v=0;v<8;++v)for(int c=0;c<pk.pv[a*8+v];++c){vecs.push_back(v);n[a]++;}
            EvCached out; out.bid = -1;
            if((n[0]+n[1]+n[2])%2==0){
                if(vecs.empty()){ out.bid = get_bucket({0,0,0}); out.vals.push_back({0,1}); }
                else{
                    const auto&pt=get_ptable(n[0],n[1],n[2]);
                    for(size_t b=0;b<pt.basis.size();++b){
                        u64 sm=0;
                        for(const auto&pr:pt.pairings[b]){
                            u64 pd=1;
                            for(auto[s1,s2]:pr){u64 d=dotm[vecs[s1]][vecs[s2]];if(!d){pd=0;break;}pd=mulm(pd,d);}
                            sm=addm(sm,pd);
                        }
                        if(sm) out.vals.push_back({(uint8_t)b,sm});
                    }
                    if(!out.vals.empty()) out.bid = get_bucket({n[0],n[1],n[2]});
                }
            }
            return ev_cache.emplace(pk,move(out)).first->second;
        };
        for(int kd = 0; kd <= target_kd; ++kd){
            int pkd = target_kd - kd;
            if(pkd < 0 || pkd > max_pkd || ny_grp[kd].empty() || pk_grp[pkd].empty()) continue;
            for(const auto& [pvn, ny_list] : ny_grp[kd]){
                for(const auto& [pvp, pk_list] : pk_grp[pkd]){
                    PVK pvt; int ns = 0;
                    for(int i=0;i<24;++i){pvt.pv[i]=pvn.pv[i]+pvp.pv[i]; ns+=pvt.pv[i];}
                    if(ns & 1) continue;
                    const auto& evr = get_ev(pvt);
                    if(evr.bid < 0) continue;
                    TrBucket& tb = out_ev.buckets[evr.bid];
                    for(const auto& ny : ny_list){
                        APND ak{}; memcpy(ak.pp, ny.pp, 6); ak.nds = ny.nds;
                        for(const auto& pk : pk_list){
                            ak.a = pk.a;
                            u64 prod = mulm(ny.nv, pk.pv_c);
                            u64* row = tb.get_row(ak);
                            for(auto [c2v, evv] : evr.vals) row[c2v] = addm(row[c2v], mulm(prod, evv));
                        }
                    }
                }
            }
        }
        auto _t7 = clk::now(); t_ev += sec(_t6, _t7);
    }
    size_t tot_rows = 0; for (auto& b : out_ev.buckets) tot_rows += b.sz;
    if(verbose) cerr<<"    PROFILE ("<<g.name<<"): tot="<<sec(_tg0,clk::now())<<"s (contract="<<t_contract<<" dmap="<<t_dmap<<" n4="<<t_n4<<" pexp="<<t_pexp<<" ev="<<t_ev<<") buckets="<<out_ev.buckets.size()<<" rows="<<tot_rows<<"\n";
}

void expand_pp_k4_flat(const Idx&a0,const uint8_t pp[6],u64 coeff,FlatMap<Idx,IdxHash>&out){
    static const u64 inv2=invm(2);
    const u64 neg1=subm(0,1), n_inv2=subm(0,inv2);
    static const int lin_n[6] = {2, 2, 2, 4, 4, 4};
    static const int lin_d[6][4] = {{-1,0,0,0},{-1,1,0,0},{-1,2,0,0},{-1,0,1,3},{-1,0,2,5},{-1,1,2,4}};
    const u64 lin_c[6][4] = {
        {1, neg1, 0, 0}, {1, neg1, 0, 0}, {1, neg1, 0, 0},
        {inv2, n_inv2, n_inv2, inv2}, {inv2, n_inv2, n_inv2, inv2}, {inv2, n_inv2, n_inv2, inv2}
    };
    FlatMap<Idx,IdxHash> cur, nxt;
    cur.init(16); nxt.init(16);
    cur.add(a0, coeff);
    for(int f=0;f<6;++f)for(int cnt=0;cnt<pp[f];++cnt){
        nxt.clear();
        for(uint32_t ci : cur.active){
            u64 cv = cur.vals[ci]; if(!cv) continue;
            const Idx& ix = cur.keys[ci];
            for(int q=0;q<lin_n[f];++q){
                Idx nx = ix; int dj = lin_d[f][q]; if(dj>=0) nx.a[dj]--;
                nxt.add(nx, mulm(cv, lin_c[f][q]));
            }
        }
        cur.swap_with(nxt);
    }
    for(uint32_t ci : cur.active){
        u64 cv = cur.vals[ci]; if(!cv) continue;
        const Idx& ix = cur.keys[ci];
        if(is_scaleless_k4(ix)) continue;
        out.add(canon_k4(ix), cv);
    }
}

struct Job {
    string hel, outpath;
    int refs[4];
    uint64_t seed;
    vector<char> gnames;
    vector<GraphEvCompact> g_evs;
    ofstream ofs;
};

int main(int argc, char** argv) {
    init_ibp_tables();
    string gsel="all", only_ds="both", data_dir="";
    int nf3=0, order_k=4, eps_count=1, extra_sp=0;
    u64 eps_start=100003, eps_step=10007; bool verbose=false;
    vector<Job> jobs;
    for(int i=1;i<argc;++i){
        string a=argv[i];
        if(a=="--graph")gsel=argv[++i];
        else if(a=="--nf3")nf3=atoi(argv[++i]);
        else if(a=="--orderk")order_k=atoi(argv[++i]);
        else if(a=="--eps-start")eps_start=stoull(argv[++i]);
        else if(a=="--eps-step")eps_step=stoull(argv[++i]);
        else if(a=="--eps-count")eps_count=atoi(argv[++i]);
        else if(a=="--extra-sp")extra_sp=atoi(argv[++i]);
        else if(a=="--ds")only_ds=argv[++i];
        else if(a=="--data-dir")data_dir=argv[++i];
        else if(a=="-v")verbose=true;
        else if(a=="--job"){Job j;j.hel=argv[++i];for(int q=0;q<4;++q)j.refs[q]=atoi(argv[++i]);j.seed=stoull(argv[++i]);j.outpath=argv[++i];jobs.push_back(move(j));}
    }
    assert(!jobs.empty());
    if (data_dir.empty()) {
        if (ifstream("./data/graphs3l_diags.txt").good()) data_dir = "./data";
        else if (ifstream("./submission/data/graphs3l_diags.txt").good()) data_dir = "./submission/data";
        else data_dir = "./work/PC-003480";
    }
    auto gs=load_graphs_and_perms(data_dir+"/graphs3l_diags.txt", data_dir+"/perms3l.txt");
    unordered_set<APK,APKH> unique_ap;
    set<array<int,3>> n_triples;
    for(size_t ji=0;ji<jobs.size();++ji){
        Job& J=jobs[ji]; Kin K=make_kin(J.seed,J.hel,J.refs);
        J.ofs.open(J.outpath);
        J.ofs<<"HEADER "<<K.s<<" "<<K.t<<" "<<K.u<<" "<<K.pref_mmpp<<" "<<K.A4_tree_pt<<" "<<K.A4_f3_mppp_ref<<" "<<K.A4_f3_pppp_ref<<"\n";
        cerr<<"[Job "<<ji<<"] hel="<<J.hel<<" seed="<<J.seed<<" refs=("<<J.refs[0]<<J.refs[1]<<J.refs[2]<<J.refs[3]<<") -> "<<J.outpath<<"\n";
        for(const auto&g:gs){
            if(gsel!="all"&&gsel.find(g.name)==string::npos)continue;
            GraphEvCompact ev;
            accumulate_graph_ev(g,K,nf3,order_k,ev,verbose);
            for(const auto& tb : ev.buckets){
                if(tb.tr[0]+tb.tr[1]+tb.tr[2]==0){
                    for(uint32_t ci : tb.active){APK ak{};ak.a=tb.keys[ci].a;memcpy(ak.pp,tb.keys[ci].pp,6);unique_ap.insert(ak);}
                } else {
                    n_triples.insert(tb.tr);
                    const auto& pt = get_ptable(tb.tr[0],tb.tr[1],tb.tr[2]);
                    for(uint32_t ci : tb.active){
                        const APND& src = tb.keys[ci];
                        for(const auto& ct : pt.basis){APK ak{};ak.a=src.a;for(int i=0;i<6;++i)ak.pp[i]=src.pp[i]+(uint8_t)ct.c[i];unique_ap.insert(ak);}
                    }
                }
            }
            J.gnames.push_back(g.name); J.g_evs.push_back(move(ev));
        }
    }
    auto _tk0 = clk::now();
    unordered_set<Idx,IdxHash> all_k4_union;
    FlatMap<Idx,IdxHash> tmp_k4; tmp_k4.init(64);
    for(const auto& ak : unique_ap){
        tmp_k4.clear(); expand_pp_k4_flat(ak.a, ak.pp, 1, tmp_k4);
        for(uint32_t ci : tmp_k4.active) all_k4_union.insert(tmp_k4.keys[ci]);
    }
    cerr<<"Total unique AP="<<unique_ap.size()<<" -> unique K4="<<all_k4_union.size()<<" ("<<sec(_tk0,clk::now())<<"s) | n_triples="<<n_triples.size()<<"\n";
    vector<string> ds_list=(only_ds=="both")?vector<string>{"fdh","cdr"}:vector<string>{only_ds};
    IBPTable ibp;
    vector<FlatMap<APK,APKH>> apms(ds_list.size());
    for (auto& m : apms) m.init(4096);
    FlatMap<Idx,IdxHash> k4m; k4m.init(2048);
    for(int k=0;k<eps_count;++k){
        auto _te0 = clk::now();
        u64 eps=(eps_start+(u64)k*eps_step)%MOD, D_mod=subm(4,mulm(2,eps));
        map<array<int,3>,vector<vector<u64>>> ginvs;
        for(auto&tr:n_triples) ginvs[tr]=get_ptable(tr[0],tr[1],tr[2]).build_Ginv(D_mod);
        ibp.build(all_k4_union,D_mod,extra_sp,verbose&&k==0);
        auto _te1 = clk::now();
        u64 Dsp[2][16];
        for (size_t di = 0; di < ds_list.size(); ++di) {
            u64 Ds_mod = (ds_list[di] == "fdh") ? 4 : D_mod;
            Dsp[di][0] = 1; for(int i=1;i<16;++i) Dsp[di][i] = mulm(Dsp[di][i-1], Ds_mod);
        }
        for(auto&J:jobs){
            vector<vector<array<u64,5>>> results(ds_list.size(), vector<array<u64,5>>(J.gnames.size()));
            for(size_t gi=0;gi<J.gnames.size();++gi){
                for(auto& m : apms) m.clear();
                for(const auto& tb : J.g_evs[gi].buckets){
                    if(tb.tr[0]+tb.tr[1]+tb.tr[2]==0){
                        for(uint32_t ci : tb.active){
                            u64 cv = tb.pool[tb.offs[ci]]; if(!cv) continue;
                            const APND& src = tb.keys[ci];
                            APK ak{}; ak.a = src.a; memcpy(ak.pp, src.pp, 6);
                            for(size_t di=0;di<ds_list.size();++di) apms[di].add(ak, mulm(cv, Dsp[di][src.nds]));
                        }
                    } else {
                        const auto& pt = get_ptable(tb.tr[0],tb.tr[1],tb.tr[2]);
                        const auto& gm = ginvs.at(tb.tr);
                        int B = tb.B;
                        for(uint32_t ci : tb.active){
                            const u64* row = &tb.pool[tb.offs[ci]];
                            const APND& src = tb.keys[ci];
                            for(int c1=0;c1<B;++c1){
                                u64 acc = 0;
                                for(int c2=0;c2<B;++c2) if(row[c2] && gm[c2][c1]) acc = addm(acc, mulm(row[c2], gm[c2][c1]));
                                if(!acc) continue;
                                APK ak{}; ak.a = src.a;
                                for(int i=0;i<6;++i) ak.pp[i] = src.pp[i] + (uint8_t)pt.basis[c1].c[i];
                                for(size_t di=0;di<ds_list.size();++di) apms[di].add(ak, mulm(acc, Dsp[di][src.nds]));
                            }
                        }
                    }
                }
                for(size_t di=0;di<ds_list.size();++di){
                    k4m.clear();
                    for(uint32_t ci : apms[di].active) if(apms[di].vals[ci]) expand_pp_k4_flat(apms[di].keys[ci].a, apms[di].keys[ci].pp, apms[di].vals[ci], k4m);
                    results[di][gi] = ibp.eval_flat(k4m);
                }
            }
            for(size_t di=0;di<ds_list.size();++di){
                J.ofs<<"EPS "<<eps<<" DS "<<ds_list[di]<<"\n";
                for(size_t gi=0;gi<J.gnames.size();++gi){
                    J.ofs<<"G "<<J.gnames[gi]; for(int m=0;m<5;++m) J.ofs<<" "<<results[di][gi][m]; J.ofs<<"\n";
                }
            }
        }
        if(verbose&&(k==0||(k+1)%5==0)) cerr<<"  Completed eps "<<(k+1)<<"/"<<eps_count<<" (ibp="<<sec(_te0,_te1)<<"s eval="<<sec(_te1,clk::now())<<"s)\n";
        for(auto&J:jobs) J.ofs.flush();
    }
    return 0;
}
