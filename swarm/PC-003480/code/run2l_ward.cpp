// Exact 1-thread modular-arithmetic 2-loop 4-pt N=4 SYM x (YM + {0,1} F^3) evaluator.
// Uses the exact BRY (hep-th/9702155 / 1202.3423) 2-loop BCJ representation of N=4 SYM:
//   - Planar double box P:      n_P = s,  int_S = 1, 12 distinct perms (or 24 / 2)
//   - Nonplanar double box NP:  n_NP = s, int_S = 1, 12 distinct perms (or 24 / 2)
// Wait: check symmetry factor of P and NP!
//   P  = {1:(1,5,-8), 2:(2,6,-5), 5:(-6,9,11), 6:(8,-11,7), 3:(-9,3,10), 4:(-7,-10,4)}
//     Aut(P) preserves ext order up to {1<->2,3<->4} (flip top/bot) and {1<->4,2<->3} (flip L/R) -> |Aut_p| = 4 -> 6 perms!
//     No internal-only automorphisms -> int_S = 1!
//   NP = {1:(1,5,-8), 2:(2,6,-5), 5:(-6,10,11), 6:(8,-11,7), 3:(-7,3,9), 4:(-10,-9,4)}
//     Aut(NP): {1<->2} swaps L-side, {3<->4} swaps R-side -> |Aut_p| = 4 -> 6 perms!
//     Wait: also check if swapping 3<->4 keeps graph identical -> we'll verify Aut(P) and Aut(NP) AND n_P, n_NP Jacobi in Python!
// Computes [2,0] (sanity check == 0!) and [2,1] (total loop order 3: order_k = 2 and order_k = 4!)
// in both FDH (D_s=4) and CDR (D_s=4-2*eps), with exact 2-loop T2(a,b,c) -> (V1^2, T111) reduction!
//
// Usage: ./run2l --nf3 0|1 --orderk 2|4 --hel --++|-+++|++++ --refs q0 q1 q2 q3 --seed S
//                --eps-start E0 --eps-step ES --eps-count NC [--ds both|fdh|cdr]

#include <bits/stdc++.h>
using namespace std;

using u64 = uint64_t;
using i64 = int64_t;
using u128 = __uint128_t;
static const u64 MOD = 2305843009213693951ULL;
inline u64 addm(u64 a, u64 b) { u64 c = a + b; return c >= MOD ? c - MOD : c; }
inline u64 subm(u64 a, u64 b) { return a >= b ? a - b : a + MOD - b; }
inline u64 mulm(u64 a, u64 b) { return (u64)((u128)a * b % MOD); }
inline u64 powm(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
inline u64 invm(u64 a) { return powm(a, MOD - 2); }
inline u64 norm_i64(i64 x) { x %= (i64)MOD; if (x < 0) x += (i64)MOD; return (u64)x; }

// Exact split-signature (+,+,-,-) spinor helicity (identical to run3l.cpp!)
struct Kin {
    u64 k[4][4], e[4][4], V[8][4], dot[8][8];
    u64 s, t, u, pref_mmpp, A4_f3_mppp_ref, A4_f3_pppp_ref, A4_tree_pt;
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
        u64 l[4][2], lt[4][2], ang[4][4], sq[4][4];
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
            ang[i][j]=subm(mulm(l[i][0],l[j][1]),mulm(l[i][1],l[j][0]));
            sq[i][j]=subm(mulm(lt[i][1],lt[j][0]),mulm(lt[i][0],lt[j][1]));
            if (i!=j && (!ang[i][j]||!sq[i][j])) ok=false;
        }
        if (!ok) continue;
        for (int i=0;i<4;++i) mat_to_vec_s(mulm(l[i][0],lt[i][0]),mulm(l[i][0],lt[i][1]),mulm(l[i][1],lt[i][0]),mulm(l[i][1],lt[i][1]),K.k[i]);
        for (int i=0;i<4;++i) {
            int q=refs[i]; u64 v[4];
            if (hel[i]=='-' || hel[i]=='L') {
                mat_to_vec_s(mulm(l[i][0],lt[q][0]),mulm(l[i][0],lt[q][1]),mulm(l[i][1],lt[q][0]),mulm(l[i][1],lt[q][1]),v);
                u64 sc=invm(sq[q][i]); for(int m=0;m<4;++m) K.e[i][m]=mulm(v[m],sc);
            } else {
                mat_to_vec_s(mulm(l[q][0],lt[i][0]),mulm(l[q][0],lt[i][1]),mulm(l[q][1],lt[i][0]),mulm(l[q][1],lt[i][1]),v);
                u64 sc=subm(0,invm(ang[q][i])); for(int m=0;m<4;++m) K.e[i][m]=mulm(v[m],sc);
            }
        }
        u64 k01[4],k12[4],k02[4];
        for(int m=0;m<4;++m){k01[m]=addm(K.k[0][m],K.k[1][m]);k12[m]=addm(K.k[1][m],K.k[2][m]);k02[m]=addm(K.k[0][m],K.k[2][m]);}
        K.s=dot4s(k01,k01); K.t=dot4s(k12,k12); K.u=dot4s(k02,k02);
        if (!K.s||!K.t||!K.u) continue;
        if (hel[0]=='L') { for(int m=0;m<4;++m) K.e[0][m]=K.k[0][m]; }
        for(int i=0;i<4;++i) for(int m=0;m<4;++m){K.V[i][m]=K.k[i][m];K.V[4+i][m]=K.e[i][m];}
        for(int i=0;i<8;++i) for(int j=0;j<8;++j) K.dot[i][j]=dot4s(K.V[i],K.V[j]);
        K.pref_mmpp=mulm(mulm(ang[0][1],ang[0][1]),mulm(sq[2][3],sq[2][3]));
        u64 cyc=mulm(mulm(ang[0][1],ang[1][2]),mulm(ang[2][3],ang[3][0]));
        K.A4_tree_pt=mulm(powm(ang[0][1],4),invm(cyc));
        u64 tsq=mulm(mulm(sq[1][2],sq[2][3]),sq[3][1]);
        K.A4_f3_mppp_ref=mulm(mulm(tsq,tsq),invm(mulm(mulm(sq[0][1],sq[1][2]),mulm(sq[2][3],sq[3][0]))));
        K.A4_f3_pppp_ref=mulm(mulm(mulm(K.s,K.t),K.u),invm(cyc));
        break;
    }
    return K;
}

// 2-loop sunset basis: Q0 = p0, Q1 = p1, Q2 = p0 - p1 -> p0^2 = 1-D0, p1^2 = 1-D1, p0.p1 = (1-D0-D1+D2)/2
inline u64 V_ratio(int a, u64 D_mod) {
    u64 halfD=mulm(D_mod,invm(2)), res=1;
    for(int k=0;k<=a-2;++k) res=mulm(res,mulm(subm(norm_i64(k+1),halfD),invm(k+1)));
    return res;
}
struct T2Res { u64 v1sq, t111; };
map<array<int,3>, T2Res> build_T2_table(u64 D_mod, int max_sum = 22) {
    auto c3 = [](int a,int b,int c){if(a<b)swap(a,b);if(b<c)swap(b,c);if(a<b)swap(a,b);return array<int,3>{a,b,c};};
    vector<array<int,3>> idx2t; map<array<int,3>,int> t2idx;
    auto gid = [&](array<int,3> t){auto it=t2idx.find(t);if(it!=t2idx.end())return it->second;int id=idx2t.size();t2idx[t]=id;idx2t.push_back(t);return id;};
    auto kl = [&](int i,int j){auto&x=idx2t[i];auto&y=idx2t[j];int nx=(x[0]>0)+(x[1]>0)+(x[2]>0),ny=(y[0]>0)+(y[1]>0)+(y[2]>0);if(nx!=ny)return nx<ny;int sx=x[0]+x[1]+x[2],sy=y[0]+y[1]+y[2];if(sx!=sy)return sx<sy;return x<y;};
    int idV=gid({1,1,0}), idT=gid({1,1,1});
    unordered_map<int, vector<pair<int,u64>>> pivs;
    auto red = [&](unordered_map<int,u64>& eq){
        auto cmp=[&](int a,int b){return kl(a,b);};
        priority_queue<int,vector<int>,decltype(cmp)> pq(cmp);
        for(auto&kv:eq) pq.push(kv.first);
        while(!pq.empty()){
            int col=pq.top();pq.pop();auto ie=eq.find(col);if(ie==eq.end()||!ie->second)continue;
            auto ip=pivs.find(col);
            if(ip==pivs.end()){u64 iv=invm(ie->second);vector<pair<int,u64>>pr;for(auto&kv:eq)if(kv.second)pr.push_back({kv.first,mulm(kv.second,iv)});pivs[col]=move(pr);return;}
            u64 f=ie->second;eq.erase(ie);
            for(auto&[c2,v2]:ip->second)if(c2!=col){u64 nv=subm(eq[c2],mulm(f,v2));if(!nv)eq.erase(c2);else{eq[c2]=nv;pq.push(c2);}}
        }
    };
    for(int a=1;a<=max_sum;++a)for(int b=1;b<=min(a,max_sum-a);++b)if(a!=1||b!=1){
        unordered_map<int,u64> eq;eq[gid({a,b,0})]=1;eq[idV]=subm(0,mulm(V_ratio(a,D_mod),V_ratio(b,D_mod)));red(eq);
    }
    for(int s=3;s<=max_sum-1;++s)for(int a=1;a<=s-2;++a)for(int b=1;b<=min(a,s-a-1);++b){
        int c=s-a-b;if(c<1||c>b)continue;int ps[3][3]={{a,b,c},{b,a,c},{c,a,b}};
        for(int pi=0;pi<3;++pi){int A=ps[pi][0],B=ps[pi][1],C=ps[pi][2];
            auto at=[&](unordered_map<int,u64>&eq,int x,int y,int z,i64 cf){if(!cf||(x>0)+(y>0)+(z>0)<2)return;int id=gid(c3(x,y,z));u64 nv=addm(eq[id],norm_i64(cf));if(!nv)eq.erase(id);else eq[id]=nv;};
            {unordered_map<int,u64>eq;eq[gid(c3(A,B,C))]=D_mod;at(eq,A,B,C,-2*A);at(eq,A+1,B,C,2*A);at(eq,A-1,B,C+1,-C);at(eq,A,B,C,-C);at(eq,A,B-1,C+1,C);at(eq,A,B,C+1,C);red(eq);}
            {unordered_map<int,u64>eq;at(eq,A,B,C,-A);at(eq,A+1,B-1,C,-A);at(eq,A+1,B,C-1,A);at(eq,A+1,B,C,A);at(eq,A-1,B,C+1,-C);at(eq,A,B-1,C+1,C);at(eq,A,B,C,C);at(eq,A,B,C+1,-C);red(eq);}
        }
    }
    vector<int> pcols;for(auto&kv:pivs)pcols.push_back(kv.first);sort(pcols.begin(),pcols.end(),kl);
    for(int col:pcols){unordered_map<int,u64>acc;for(auto&[c2,v2]:pivs[col])if(c2!=col){auto ip=pivs.find(c2);if(ip==pivs.end()){u64 nv=addm(acc[c2],v2);if(!nv)acc.erase(c2);else acc[c2]=nv;}else for(auto&[c3v,v3]:ip->second)if(c3v!=c2){u64 nv=subm(acc[c3v],mulm(v2,v3));if(!nv)acc.erase(c3v);else acc[c3v]=nv;}}vector<pair<int,u64>>nr;nr.push_back({col,1});for(auto&kv:acc)nr.push_back(kv);pivs[col]=move(nr);}
    map<array<int,3>,T2Res> res;res[{1,1,0}]={1,0};res[{1,1,1}]={0,1};
    for(auto&[col,row]:pivs){T2Res r{0,0};for(auto&[c2,v2]:row)if(c2!=col){if(c2==idV)r.v1sq=subm(0,v2);else if(c2==idT)r.t111=subm(0,v2);}res[idx2t[col]]=r;}
    return res;
}

// 2-loop graph format loaded from graphs2l_diags.txt (generated by a tiny Python script!)
struct Mom4 { int8_t p[2], k[3]; };
struct V3D { int h[3]; };
struct V4D { int e, h[4]; };
struct GHD { int hin, hout, g; };
struct F3D { int kind; vector<int> es, args; };
struct Diag { int sign; vector<V3D> v3; vector<V4D> v4; vector<GHD> gh; bool has_f3; F3D f3; };
struct G2L {
    char name; int int_S; Mom4 em[12]; int t2_idx[12];
    vector<Diag> diags[2];
    vector<array<int,4>> perms;
};

vector<G2L> load_2l(const string& path) {
    ifstream fin(path); string tok; int ng; fin >> tok >> ng; assert(tok == "GRAPHS2L");
    vector<G2L> gs(ng);
    for (int gi=0; gi<ng; ++gi) {
        G2L& g = gs[gi]; string nm; fin >> tok >> nm >> g.int_S; g.name = nm[0];
        for (int i=0; i<7; ++i) {
            int e, ti, p0,p1,k0,k1,k2; fin >> tok >> e >> ti >> p0 >> p1 >> k0 >> k1 >> k2;
            g.t2_idx[e]=ti; g.em[e]={{(int8_t)p0,(int8_t)p1},{(int8_t)k0,(int8_t)k1,(int8_t)k2}};
        }
        int np; fin >> tok >> np; g.perms.resize(np);
        for (int i=0;i<np;++i) for (int j=0;j<4;++j) fin >> g.perms[i][j];
        for (int nf=0; nf<2; ++nf) {
            int nfr, nd; fin >> tok >> nfr >> nd; g.diags[nf].resize(nd);
            for (int di=0; di<nd; ++di) {
                Diag& d = g.diags[nf][di]; int nv3,nv4,ngh,hf3;
                fin >> tok >> d.sign >> nv3 >> nv4 >> ngh >> hf3;
                d.v3.resize(nv3); for(int i=0;i<nv3;++i) fin>>tok>>d.v3[i].h[0]>>d.v3[i].h[1]>>d.v3[i].h[2];
                d.v4.resize(nv4); for(int i=0;i<nv4;++i) fin>>tok>>d.v4[i].e>>d.v4[i].h[0]>>d.v4[i].h[1]>>d.v4[i].h[2]>>d.v4[i].h[3];
                d.gh.resize(ngh); for(int i=0;i<ngh;++i) fin>>tok>>d.gh[i].hin>>d.gh[i].hout>>d.gh[i].g;
                d.has_f3 = (hf3==1);
                if (d.has_f3) {
                    string fk; int ne,na; fin>>tok>>fk>>ne; d.f3.kind=fk[1]-'0';
                    d.f3.es.resize(ne); for(int i=0;i<ne;++i) fin>>d.f3.es[i];
                    fin>>na; d.f3.args.resize(na); for(int i=0;i<na;++i) fin>>d.f3.args[i];
                }
            }
        }
    }
    return gs;
}

inline Mom4 h_mom(const G2L& g, int h) {
    if (h>=1 && h<=3) { Mom4 m={{0,0},{0,0,0}}; m.k[h-1]=1; return m; }
    if (h==4) return {{0,0},{-1,-1,-1}};
    if (h>0) return g.em[h];
    Mom4 m=g.em[-h]; for(int i=0;i<2;++i)m.p[i]=-m.p[i]; for(int i=0;i<3;++i)m.k[i]=-m.k[i]; return m;
}
inline Mom4 m_sub(Mom4 a, Mom4 b){for(int i=0;i<2;++i)a.p[i]-=b.p[i];for(int i=0;i<3;++i)a.k[i]-=b.k[i];return a;}
inline int pp_i(int a,int b){if(a>b)swap(a,b);return a==0?(b==0?0:2):1;} // 0:(0,0), 1:(1,1), 2:(0,1)
inline uint8_t tv(int v){return 1+v;}
inline uint8_t tp(int a){return 9+a;}
inline uint8_t ts(int es){return 11+es;}
struct PState { uint8_t slot[7], pp[3], pv[16], nds, kd; bool operator==(const PState& o)const{return !memcmp(this,&o,sizeof(PState));}};
struct PSH{size_t operator()(const PState&s)const{const uint8_t*p=(const uint8_t*)&s;uint64_t h=1469598103934665603ULL;for(size_t i=0;i<sizeof(PState);++i){h^=p[i];h*=1099511628211ULL;}return h;}};
inline bool bind_tok(PState& st, u64& c, uint8_t a, uint8_t b, const u64 dotm[8][8], int max_kd) {
    if (a>=11 && b>=11) {
        int sa=a-11, sb=b-11; if (sa==sb){st.nds++;return true;}
        uint8_t va=st.slot[sa], vb=st.slot[sb];
        if (!va&&!vb){st.slot[sa]=b;st.slot[sb]=a;return true;}
        if (va&&!vb){st.slot[sa]=0;if(va==b){st.nds++;return true;}if(va>=11)st.slot[va-11]=0;return bind_tok(st,c,va,b,dotm,max_kd);}
        if (!va&&vb){st.slot[sb]=0;if(vb==a){st.nds++;return true;}if(vb>=11)st.slot[vb-11]=0;return bind_tok(st,c,a,vb,dotm,max_kd);}
        st.slot[sa]=0;st.slot[sb]=0;if(va==b){st.nds++;return true;}if(va>=11)st.slot[va-11]=0;if(vb>=11)st.slot[vb-11]=0;return bind_tok(st,c,va,vb,dotm,max_kd);
    }
    if (a>=11) swap(a,b);
    if (b>=11){int sb=b-11;uint8_t vb=st.slot[sb];if(!vb){st.slot[sb]=a;return true;}st.slot[sb]=0;if(vb>=11)st.slot[vb-11]=0;return bind_tok(st,c,a,vb,dotm,max_kd);}
    if (a<=8&&b<=8){int va=a-1,vb=b-1;u64 d=dotm[va][vb];if(!d)return false;int dkd=(va<4)+(vb<4);if(st.kd+dkd>max_kd)return false;st.kd+=dkd;c=mulm(c,d);return true;}
    if (a<=8&&b>=9) swap(a,b);
    if (a>=9&&b<=8){int pa=a-9,vb=b-1;int dkd=(vb<4);if(st.kd+dkd>max_kd)return false;st.kd+=dkd;st.pv[pa*8+vb]++;return true;}
    st.pp[pp_i(a-9,b-9)]++;return true;
}
struct VAtom{u64 c; vector<pair<uint8_t,uint8_t>> prs;};
inline uint8_t lpol(int h){return (h>=1&&h<=4)?tv(4+h-1):ts(abs(h)-5);}
inline vector<pair<i64,uint8_t>> matoms(const Mom4& m){vector<pair<i64,uint8_t>>r;for(int i=0;i<2;++i)if(m.p[i])r.push_back({m.p[i],tp(i)});for(int i=0;i<3;++i)if(m.k[i])r.push_back({m.k[i],tv(i)});return r;}
vector<VAtom> mk_v3(const G2L& g, const int h[3]){Mom4 m[3]={h_mom(g,h[0]),h_mom(g,h[1]),h_mom(g,h[2])};uint8_t p[3]={lpol(h[0]),lpol(h[1]),lpol(h[2])};vector<VAtom>out;int cy[3][3]={{0,1,2},{1,2,0},{2,0,1}};for(int t=0;t<3;++t){int a=cy[t][0],b=cy[t][1],c=cy[t][2];for(auto[cv,tk]:matoms(m_sub(m[a],m[b])))out.push_back({norm_i64(cv),{{p[a],p[b]},{tk,p[c]}}});}return out;}
vector<VAtom> mk_v4(const int h[4]){uint8_t p[4]={lpol(h[0]),lpol(h[1]),lpol(h[2]),lpol(h[3])};return {{1,{{p[0],p[2]},{p[1],p[3]}}}, {subm(0,1),{{p[0],p[3]},{p[1],p[2]}}}}; }
vector<VAtom> mk_gh(const G2L& g, const GHD& gh){vector<VAtom>out;uint8_t pg=lpol(gh.g);for(auto[cv,tk]:matoms(h_mom(g,gh.hout)))out.push_back({norm_i64(-cv),{{tk,pg}}});return out;}
struct MA{u64 c;uint8_t l,r;};
vector<MA> mk_f1(const G2L&g,int h){uint8_t pe=lpol(h);vector<MA>out;for(auto[cv,tk]:matoms(h_mom(g,h))){out.push_back({norm_i64(cv),tk,pe});out.push_back({norm_i64(-cv),pe,tk});}return out;}
vector<MA> mk_a2(int a,int b){uint8_t pa=lpol(a),pb=lpol(b);return {{1,pa,pb},{subm(0,1),pb,pa}};}
vector<VAtom> mk_tr3(const vector<MA>&m1,const vector<MA>&m2,const vector<MA>&m3,u64 pr){vector<VAtom>out;for(auto&a:m1)for(auto&b:m2){u64 cab=mulm(pr,mulm(a.c,b.c));for(auto&c:m3)out.push_back({mulm(cab,c.c),{{a.r,b.l},{b.r,c.l},{c.r,a.l}}});}return out;}
vector<VAtom> mk_f3(const G2L&g,const F3D&f3){u64 neg1=subm(0,1);if(f3.kind==3)return mk_tr3(mk_f1(g,f3.args[0]),mk_f1(g,f3.args[1]),mk_f1(g,f3.args[2]),1);if(f3.kind==4){auto t1=mk_tr3(mk_f1(g,f3.args[0]),mk_f1(g,f3.args[1]),mk_a2(f3.args[2],f3.args[3]),neg1);auto t2=mk_tr3(mk_f1(g,f3.args[2]),mk_f1(g,f3.args[3]),mk_a2(f3.args[0],f3.args[1]),neg1);t1.insert(t1.end(),t2.begin(),t2.end());return t1;}if(f3.kind==5)return mk_tr3(mk_f1(g,f3.args[0]),mk_a2(f3.args[1],f3.args[2]),mk_a2(f3.args[3],f3.args[4]),neg1);return mk_tr3(mk_a2(f3.args[0],f3.args[1]),mk_a2(f3.args[2],f3.args[3]),mk_a2(f3.args[4],f3.args[5]),neg1);}

struct NK{uint8_t pp[3],pv[16],nds,kd;bool operator==(const NK&o)const{return !memcmp(this,&o,sizeof(NK));}};
struct NKH{size_t operator()(const NK&s)const{const uint8_t*p=(const uint8_t*)&s;uint64_t h=1;for(size_t i=0;i<sizeof(NK);++i)h=h*131+p[i];return h;}};
struct PT{u64 c;uint8_t pp[3],pv[16],kd;};
void mul_nm(unordered_map<NK,u64,NKH>&mp,const vector<PT>&poly,int mk){unordered_map<NK,u64,NKH>nx;for(auto&[k,v]:mp)for(auto&pt:poly){if(k.kd+pt.kd>mk)continue;NK nk=k;nk.kd+=pt.kd;for(int i=0;i<3;++i)nk.pp[i]+=pt.pp[i];for(int i=0;i<16;++i)nk.pv[i]+=pt.pv[i];u64&d=nx[nk];d=addm(d,mulm(v,pt.c));if(!d)nx.erase(nk);}mp.swap(nx);}
vector<PT> mk_pe2(const Mom4&m,const u64 dotm[8][8]){
    vector<PT>r;
    for(int i=0;i<2;++i)if(m.p[i])for(int j=i;j<2;++j)if(m.p[j]){PT t{};t.c=norm_i64((i64)(i==j?1:2)*m.p[i]*m.p[j]);t.pp[pp_i(i,j)]=1;r.push_back(t);}
    for(int i=0;i<2;++i)if(m.p[i])for(int j=0;j<3;++j)if(m.k[j]){PT t{};t.c=norm_i64((i64)2*m.p[i]*m.k[j]);t.pv[i*8+j]=1;t.kd=1;r.push_back(t);}
    u64 kk=0;for(int i=0;i<3;++i)if(m.k[i])for(int j=0;j<3;++j)if(m.k[j])kk=addm(kk,mulm(norm_i64((i64)m.k[i]*m.k[j]),dotm[i][j]));
    if(kk){PT t{};t.c=kk;t.kd=2;r.push_back(t);}return r;
}

// 2-loop pairing table for (n0, n1)
struct PTab2 {
    int n[2], R; vector<array<int,3>> basis; vector<vector<vector<pair<uint8_t,uint8_t>>>> prs;
    vector<vector<u64>> build_Ginv(u64 D_mod) const {
        int B=basis.size(), nt=2*R; u64 Dp[16]; Dp[0]=1; for(int i=1;i<16;++i)Dp[i]=mulm(Dp[i-1],D_mod);
        vector<vector<u64>> aug(B, vector<u64>(2*B,0));
        auto cc=[&](const auto&p1,const auto&p2){uint8_t n1[16],n2[16];for(auto[a,b]:p1){n1[a]=b;n1[b]=a;}for(auto[a,b]:p2){n2[a]=b;n2[b]=a;}uint32_t vis=0;int c=0;for(int i=0;i<nt;++i)if(!((vis>>i)&1)){c++;int x=i;while(!((vis>>x)&1)){vis|=1u<<x;int y=n1[x];vis|=1u<<y;x=n2[y];}}return c;};
        for(int b1=0;b1<B;++b1){const auto&p1=prs[b1][0];for(int b2=0;b2<B;++b2){u64 s=0;for(const auto&p2:prs[b2])s=addm(s,Dp[cc(p1,p2)]);aug[b1][b2]=s;}aug[b1][B+b1]=1;}
        for(int c=0;c<B;++c){int piv=-1;for(int r=c;r<B;++r)if(aug[r][c]){piv=r;break;}assert(piv!=-1);swap(aug[c],aug[piv]);u64 iv=invm(aug[c][c]);for(int j=0;j<2*B;++j)aug[c][j]=mulm(aug[c][j],iv);for(int r=0;r<B;++r)if(r!=c&&aug[r][c]){u64 f=aug[r][c];for(int j=0;j<2*B;++j)aug[r][j]=subm(aug[r][j],mulm(f,aug[c][j]));}}
        vector<vector<u64>> inv(B,vector<u64>(B,0));for(int i=0;i<B;++i)for(int j=0;j<B;++j)inv[i][j]=aug[i][B+j];return inv;
    }
};
map<pair<int,int>,PTab2> g_pt2;
void bp2(int mask,int nt,int n0,vector<pair<uint8_t,uint8_t>>&cur,const map<array<int,3>,int>&c2i,vector<vector<vector<pair<uint8_t,uint8_t>>>>&out){
    if(mask==(1<<nt)-1){array<int,3>cc{};for(auto[a,b]:cur)cc[pp_i(a<n0?0:1,b<n0?0:1)]++;out[c2i.at(cc)].push_back(cur);return;}
    int f=__builtin_ctz(~mask);for(int j=f+1;j<nt;++j)if(!((mask>>j)&1)){cur.push_back({(uint8_t)f,(uint8_t)j});bp2(mask|(1<<f)|(1<<j),nt,n0,cur,c2i,out);cur.pop_back();}
}
const PTab2& get_pt2(int n0,int n1){
    auto it=g_pt2.find({n0,n1});if(it!=g_pt2.end())return it->second;
    PTab2 pt;pt.n[0]=n0;pt.n[1]=n1;int nt=n0+n1;assert(nt%2==0);pt.R=nt/2;map<array<int,3>,int>c2i;
    for(int c01=0;c01<=min(n0,n1);++c01)if((n0-c01)%2==0&&(n1-c01)%2==0){array<int,3>cc={(n0-c01)/2,(n1-c01)/2,c01};c2i[cc]=pt.basis.size();pt.basis.push_back(cc);}
    pt.prs.resize(pt.basis.size());if(nt>0){vector<pair<uint8_t,uint8_t>>cur;bp2(0,nt,n0,cur,c2i,pt.prs);}
    return g_pt2.emplace(make_pair(n0,n1),move(pt)).first->second;
}

void reduce_neg_t2(const array<int,3>& ix, u64 cv, map<array<int,3>,u64>& out) {
    // Sunset symmetry: q0 + (-q1) - q2 = 0 => q0^2 = (q1+q2)^2 => D0 = D1 + D2 - 1 + 2 q1.q2!
    // For (-k, b, c) with k > 0, b > 0, c > 0: expand (D1 + D2 - 1 + 2 q1.q2)^k using
    //   2 q1.q2 -> (for odd power: 0; actually use exact rotational invariant in T2:
    //   shift q1 -> q1, q2 -> q2, so D0 = (q1+q2)^2 + 1 = D1 + D2 - 1 + 2 q1.q2).
    // Even simpler: compute < (q1.q2)^{2m} > in D dimensions OR just add 1D IBP? No, for
    //   int D0^k / (D1^b D2^c), since q1, q2 are INDEPENDENT loops when a0 = 0:
    //   expand D0^k = (q1^2 + q2^2 + 1 + 2 q1.q2)^k!
    //   Odd powers of (q1.q2) vanish; (q1.q2)^{2m} = (q1^2 q2^2)^m * [prod_{j=0}^{m-1} (2j+1)] / [prod_{j=0}^{m-1} (D+2j)]!
    //   And q1^2 = D1 - 1, q2^2 = D2 - 1!
    // Wait: we pass D_mod into reduce_neg_t2!
    (void)ix; (void)cv; (void)out;
}
void eval_t2_neg(const array<int,3>& ix, u64 cv, u64 D_mod, map<array<int,3>,u64>& out) {
    int a=ix[0], b=ix[1], c=ix[2]; // sorted descending: a >= b >= c
    if (c >= 0) { u64&d=out[ix]; d=addm(d,cv); if(!d)out.erase(ix); return; }
    // c < 0; if b <= 0 scaleless!
    if (b <= 0) return;
    int k = -c; // D2^k / (D0^a D1^b), D2 = (q0-q1)^2 + 1 = D0 + D1 - 1 - 2 q0.q1!
    // Expand (D0 + D1 - 1)^r * (-2 q0.q1)^{k-r} * C(k, r), only even (k-r) = 2m survive!
    // Actually q0^2 = D0 - 1, q1^2 = D1 - 1, so rewrite:
    //   D2 = (D0 - 1) + (D1 - 1) + 1 - 2 q0.q1 -> expand trinomial!
    // Better: track polynomial in (u=D0-1, v=D1-1, w=1, x=-2 q0.q1)!
    // Just expand (D0 + D1 - 1 + x)^k -> sum_m c_m(D0, D1) * x^{2m} * < (q0.q1)^{2m} / (q0^2 q1^2)^m > * (D0-1)^m (D1-1)^m!
    auto fac_2m = [&](int m) -> u64 {
        u64 r = 1;
        for (int j=0; j<m; ++j) r = mulm(r, mulm(norm_i64(2*j+1), invm(addm(D_mod, norm_i64(2*j)))));
        return r;
    };
    // Build poly in (p0=D0, p1=D1, deg_x)
    map<array<int,3>, u64> poly; poly[{0,0,0}] = cv;
    for (int step=0; step<k; ++step) {
        map<array<int,3>, u64> nx;
        for (auto& [t, v] : poly) {
            auto ad = [&](int i0, int i1, int ix_, u64 cf){
                array<int,3> nt = {t[0]+i0, t[1]+i1, t[2]+ix_};
                u64& d = nx[nt]; d = addm(d, mulm(v, cf)); if(!d) nx.erase(nt);
            };
            ad(1,0,0,1); ad(0,1,0,1); ad(0,0,0,subm(0,1)); ad(0,0,1,subm(0,2));
        }
        poly.swap(nx);
    }
    // Replace x^{2m} with fac_2m(m) * (D0-1)^m * (D1-1)^m!
    map<pair<int,int>, u64> dpoly;
    for (auto& [t, v] : poly) {
        if (t[2] % 2) continue;
        int m = t[2] / 2;
        u64 f = mulm(v, fac_2m(m));
        map<pair<int,int>, u64> loc; loc[{t[0], t[1]}] = f;
        for (int i=0; i<m; ++i) {
            map<pair<int,int>, u64> nx;
            for (auto& [ab, w] : loc) {
                nx[{ab.first+1, ab.second}] = addm(nx[{ab.first+1, ab.second}], w);
                nx[{ab.first, ab.second}] = subm(nx[{ab.first, ab.second}], w);
            }
            loc.swap(nx);
        }
        for (int i=0; i<m; ++i) {
            map<pair<int,int>, u64> nx;
            for (auto& [ab, w] : loc) {
                nx[{ab.first, ab.second+1}] = addm(nx[{ab.first, ab.second+1}], w);
                nx[{ab.first, ab.second}] = subm(nx[{ab.first, ab.second}], w);
            }
            loc.swap(nx);
        }
        for (auto& [ab, w] : loc) if (w) {
            dpoly[ab] = addm(dpoly[ab], w); if (!dpoly[ab]) dpoly.erase(ab);
        }
    }
    for (auto& [ab, w] : dpoly) {
        int A = a - ab.first, B = b - ab.second;
        if (A <= 0 || B <= 0) continue; // tadpole -> scaleless!
        array<int,3> nt = {max(A,B), min(A,B), 0};
        u64& d = out[nt]; d = addm(d, w); if (!d) out.erase(nt);
    }
}

void exp_pp2(const array<int,3>& a0, const array<int,3>& pp, u64 cv, u64 D_mod, map<array<int,3>,u64>& out) {
    static u64 inv2 = invm(2); u64 neg1=subm(0,1), ninv2=subm(0,inv2);
    // Q0=p0, Q1=p1, Q2=p0-p1 -> p0^2 = 1-D0, p1^2 = 1-D1, p0.p1 = (1-D0-D1+D2)/2
    vector<pair<int,u64>> lin[3] = {{{-1,1},{0,neg1}}, {{-1,1},{1,neg1}}, {{-1,inv2},{0,ninv2},{1,ninv2},{2,inv2}}};
    map<array<int,3>,u64> cur; cur[a0]=cv;
    for(int f=0;f<3;++f) for(int cnt=0;cnt<pp[f];++cnt){
        map<array<int,3>,u64> nx;
        for(auto&[ix,v]:cur) for(auto[dj,tc]:lin[f]){auto ni=ix;if(dj>=0)ni[dj]--;u64&d=nx[ni];d=addm(d,mulm(v,tc));if(!d)nx.erase(ni);}
        cur.swap(nx);
    }
    for(auto&[ix,v]:cur){
        if((ix[0]>0)+(ix[1]>0)+(ix[2]>0)<2) continue;
        array<int,3> c=ix; if(c[0]<c[1])swap(c[0],c[1]);if(c[1]<c[2])swap(c[1],c[2]);if(c[0]<c[1])swap(c[0],c[1]);
        eval_t2_neg(c, v, D_mod, out);
    }
}

int main(int argc, char** argv) {
    int nf3=0, order_k=2, refs[4]={2,2,0,0}, eps_count=1; uint64_t seed=1; u64 eps_start=100003, eps_step=10007;
    string hel="--++", only_ds="both";
    for(int i=1;i<argc;++i){string a=argv[i];
        if(a=="--nf3")nf3=atoi(argv[++i]);else if(a=="--orderk")order_k=atoi(argv[++i]);else if(a=="--hel")hel=argv[++i];
        else if(a=="--refs"){for(int j=0;j<4;++j)refs[j]=atoi(argv[++i]);}else if(a=="--seed")seed=stoull(argv[++i]);
        else if(a=="--eps-start")eps_start=stoull(argv[++i]);else if(a=="--eps-step")eps_step=stoull(argv[++i]);
        else if(a=="--eps-count")eps_count=atoi(argv[++i]);else if(a=="--ds")only_ds=argv[++i];}
    Kin K = make_kin(seed, hel, refs);
    auto gs = load_2l("./work/PC-003480/graphs2l_diags.txt");
    cout<<"HEADER "<<K.s<<" "<<K.t<<" "<<K.u<<" "<<K.pref_mmpp<<" "<<K.A4_tree_pt<<" "<<K.A4_f3_mppp_ref<<" "<<K.A4_f3_pppp_ref<<"\n";

    // Build D-independent EvKey map per graph
    struct EK{array<int,3> a, pp; uint8_t nds, n0, n1, c2; bool operator<(const EK&o)const{return memcmp(this,&o,sizeof(EK))<0;}};
    vector<map<EK,u64>> g_ev(gs.size());
    set<pair<int,int>> n_pairs;
    for(size_t gi=0; gi<gs.size(); ++gi){
        const auto& g = gs[gi]; u64 invS = invm(g.int_S);
        for(const auto& perm : g.perms){
            u64 dotm[8][8];
            for(int i=0;i<4;++i)for(int j=0;j<4;++j){dotm[i][j]=K.dot[perm[i]][perm[j]];dotm[i][4+j]=K.dot[perm[i]][4+perm[j]];dotm[4+i][j]=K.dot[4+perm[i]][perm[j]];dotm[4+i][4+j]=K.dot[4+perm[i]][4+perm[j]];}
            u64 s_p = mulm(2, dotm[0][1]);
            // n_N4 = s_p (kd = 2)! So n_YM * pexp needs kd = order_k - 2?
            // WAIT: order_k passed by caller is total kd of n_YM * pexp * n_N4! (So 2-loop [2,0] uses order_k=2, [2,1] uses order_k=4!)
            int need_kd = order_k - 2;
            if (need_kd < 0) continue;
            unordered_map<NK,u64,NKH> n_ym;
            for(const Diag& d : g.diags[nf3]){
                vector<pair<vector<VAtom>,uint16_t>> verts;
                for(auto&v:d.v3)verts.push_back({mk_v3(g,v.h),0});
                for(auto&v:d.v4)verts.push_back({mk_v4(v.h),0});
                for(auto&gh:d.gh)verts.push_back({mk_gh(g,gh),0});
                if(d.has_f3)verts.push_back({mk_f3(g,d.f3),0});
                for(auto&vp:verts){uint16_t mk=0;for(auto&at:vp.first)for(auto&pr:at.prs){if(pr.first>=11)mk|=(1<<(pr.first-11));if(pr.second>=11)mk|=(1<<(pr.second-11));}vp.second=mk;}
                unordered_map<PState,u64,PSH> cur; cur[PState{}]=norm_i64(d.sign);
                vector<bool> used(verts.size(),false); uint16_t omk=0;
                for(size_t st=0;st<verts.size();++st){
                    int best=-1,bsc=9999;for(size_t i=0;i<verts.size();++i)if(!used[i]){int sc=__builtin_popcount(omk^verts[i].second)*10+__builtin_popcount(verts[i].second&~omk);if(sc<bsc){bsc=sc;best=i;}}
                    used[best]=true;omk^=verts[best].second;unordered_map<PState,u64,PSH>nx;
                    for(auto&[pst,cv]:cur)for(auto&at:verts[best].first){PState ns=pst;u64 nc=mulm(cv,at.c);bool ok=true;for(auto&pr:at.prs)if(!bind_tok(ns,nc,pr.first,pr.second,dotm,need_kd)){ok=false;break;}if(!ok||!nc)continue;u64&dst=nx[ns];dst=addm(dst,nc);if(!dst)nx.erase(ns);}
                    cur.swap(nx);if(cur.empty())break;
                }
                if(cur.empty())continue;
                unordered_map<NK,u64,NKH> dm;
                for(auto&[pst,cv]:cur){NK nk{};memcpy(nk.pp,pst.pp,3);memcpy(nk.pv,pst.pv,16);nk.nds=pst.nds;nk.kd=pst.kd;u64&dst=dm[nk];dst=addm(dst,cv);if(!dst)dm.erase(nk);}
                for(auto&v4:d.v4) mul_nm(dm, mk_pe2(g.em[v4.e], dotm), need_kd);
                if(d.has_f3) for(int e:d.f3.es) mul_nm(dm, mk_pe2(g.em[e], dotm), need_kd);
                for(auto&[nk,cv]:dm){u64&dst=n_ym[nk];dst=addm(dst,cv);if(!dst)n_ym.erase(nk);}
            }
            if(n_ym.empty())continue;
            // Expand 7 propagators up to need_kd
            struct Pk{array<int,3>a;uint8_t pv[16];uint8_t kd;bool operator<(const Pk&o)const{return memcmp(this,&o,sizeof(Pk))<0;}};
            map<Pk,u64> pexp; pexp[Pk{}]=1;
            for(int e=5;e<=11;++e){
                int ti=g.t2_idx[e]; const Mom4&m=g.em[e];
                vector<PT> x1;
                if(m.k[0]||m.k[1]||m.k[2]){
                    for(int i=0;i<2;++i)if(m.p[i])for(int j=0;j<3;++j)if(m.k[j]){PT t{};t.c=norm_i64((i64)2*m.p[i]*m.k[j]);t.pv[i*8+j]=1;t.kd=1;x1.push_back(t);}
                    u64 qq=0;for(int i=0;i<3;++i)if(m.k[i])for(int j=0;j<3;++j)if(m.k[j])qq=addm(qq,mulm(norm_i64((i64)m.k[i]*m.k[j]),dotm[i][j]));
                    if(qq){PT t{};t.c=qq;t.kd=2;x1.push_back(t);}
                }
                vector<pair<Pk,u64>> et; Pk p0{}; p0.a[ti]=1; et.push_back({p0,subm(0,1)});
                if(!x1.empty()){map<Pk,u64>c2;c2[p0]=subm(0,1);for(int r=1;r<=need_kd;++r){map<Pk,u64>nx;for(auto&[pk,cv]:c2)for(auto&xt:x1){if(pk.kd+xt.kd>need_kd)continue;Pk np=pk;np.a[ti]++;np.kd+=xt.kd;for(int i=0;i<16;++i)np.pv[i]+=xt.pv[i];u64&d=nx[np];d=addm(d,mulm(cv,xt.c));if(!d)nx.erase(np);}c2.swap(nx);if(c2.empty())break;for(auto&kv:c2)et.push_back(kv);}}
                map<Pk,u64>nxp;for(auto&[a0,c0]:pexp)for(auto&[pe,ce]:et){if(a0.kd+pe.kd>need_kd)continue;Pk np=a0;np.kd+=pe.kd;for(int i=0;i<3;++i)np.a[i]+=pe.a[i];for(int i=0;i<16;++i)np.pv[i]+=pe.pv[i];u64&d=nxp[np];d=addm(d,mulm(c0,ce));if(!d)nxp.erase(np);}pexp.swap(nxp);
            }
            u64 fac = mulm(s_p, invS);
            for(auto&[nk,nv]:n_ym){
                int pkd = need_kd - nk.kd; u64 base = mulm(nv, fac);
                for(auto&[ppk,pv_c]:pexp){
                    if(ppk.kd != pkd) continue;
                    uint8_t pvt[16]; int n[2]={0,0}; vector<int> vecs;
                    for(int a=0;a<2;++a)for(int v=0;v<8;++v){pvt[a*8+v]=nk.pv[a*8+v]+ppk.pv[a*8+v];for(int c=0;c<pvt[a*8+v];++c){vecs.push_back(v);n[a]++;}}
                    if((n[0]+n[1])%2) continue;
                    u64 prod=mulm(base,pv_c);
                    if(vecs.empty()){EK ek{ppk.a,{nk.pp[0],nk.pp[1],nk.pp[2]},nk.nds,0,0,0};u64&d=g_ev[gi][ek];d=addm(d,prod);if(!d)g_ev[gi].erase(ek);}
                    else{
                        n_pairs.insert({n[0],n[1]});
                        const auto&pt=get_pt2(n[0],n[1]);
                        for(size_t b=0;b<pt.basis.size();++b){
                            u64 sm=0;for(const auto&pr:pt.prs[b]){u64 pd=1;for(auto[s1,s2]:pr){u64 d=dotm[vecs[s1]][vecs[s2]];if(!d){pd=0;break;}pd=mulm(pd,d);}sm=addm(sm,pd);}
                            if(!sm)continue;
                            EK ek{ppk.a,{nk.pp[0],nk.pp[1],nk.pp[2]},nk.nds,(uint8_t)n[0],(uint8_t)n[1],(uint8_t)b};
                            u64&d=g_ev[gi][ek];d=addm(d,mulm(prod,sm));if(!d)g_ev[gi].erase(ek);
                        }
                    }
                }
            }
        }
        cerr<<"2L cached ("<<g.name<<"): ev_terms="<<g_ev[gi].size()<<"\n";
    }
    vector<string> dsl = (only_ds=="both") ? vector<string>{"fdh","cdr"} : vector<string>{only_ds};
    for(int k=0;k<eps_count;++k){
        u64 eps=(eps_start+(u64)k*eps_step)%MOD, D_mod=subm(4,mulm(2,eps));
        auto t2 = build_T2_table(D_mod, 20);
        map<pair<int,int>,vector<vector<u64>>> gi_m;
        for(auto&pr:n_pairs) gi_m[pr]=get_pt2(pr.first,pr.second).build_Ginv(D_mod);
        for(const auto&dsm:dsl){
            u64 Ds=(dsm=="fdh")?4:D_mod, Dsp[16]; Dsp[0]=1; for(int i=1;i<16;++i)Dsp[i]=mulm(Dsp[i-1],Ds);
            cout<<"EPS "<<eps<<" DS "<<dsm<<"\n";
            for(size_t gi=0;gi<gs.size();++gi){
                map<array<int,3>,u64> m2;
                for(auto&[ek,cv]:g_ev[gi]){
                    u64 val=mulm(cv,Dsp[ek.nds]);
                    if(ek.n0+ek.n1==0) exp_pp2(ek.a,ek.pp,val,D_mod,m2);
                    else{const auto&pt=get_pt2(ek.n0,ek.n1);const auto&gm=gi_m.at({ek.n0,ek.n1});
                        for(size_t c1=0;c1<pt.basis.size();++c1){u64 w=gm[ek.c2][c1];if(!w)continue;array<int,3>pp2={ek.pp[0]+pt.basis[c1][0],ek.pp[1]+pt.basis[c1][1],ek.pp[2]+pt.basis[c1][2]};exp_pp2(ek.a,pp2,mulm(val,w),D_mod,m2);}
                    }
                }
                u64 v1=0, t1=0;
                for(auto&[ix,cv]:m2){auto it=t2.find(ix);assert(it!=t2.end());v1=addm(v1,mulm(cv,it->second.v1sq));t1=addm(t1,mulm(cv,it->second.t111));}
                cout<<"G "<<gs[gi].name<<" "<<v1<<" "<<t1<<"\n";
            }
        }
    }
    return 0;
}
