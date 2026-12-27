// Integer certificate for the one-variable chord inequalities.
// Adapted from the supplied wg3-lower2d/scripts/chords.cpp.
// Two extra origin cases use a shifted diagonal and a larger norm bound.
// Read together with chords.md. g++ -std=c++17 -O3 -o chords chords.cpp
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using std::min; using std::max; using std::vector;
using I = int64_t;
using L = __int128_t;
using U = uint64_t;
static void need(bool ok,const char *s){if(!ok)throw std::runtime_error(s);}
static I up(L a,L b){
    need(a>=0&&b>0&&a/b<INT64_MAX-1,"division");
    return I((a+b-1)/b);
}
constexpr I G=1000000; // coordinates including x, y, u
constexpr I H=G*G;     // m and large-y table scale
constexpr I F=1000000000, W=100000000; // core vector and weight scales
constexpr I kappa=259000;

struct Major {
    // u=0 is the flag for the pair estimate (A3p).
    I u,T,B,K; // tau=T/100, B is rounded up, K rounded down
    const I shift;
    Major(I gap,I tau,I A=300000,I c=0):u(gap),T(tau),shift(c) {
        if(u==0){need(tau==36,"pair positive");B=292000;K=0;return;}
        need((40900<=u&&u<=220000&&(T==36||T==92)&&A==300000&&c==0)
          ||(T==35&&A==450000&&c==150000&&u==230000)
          ||(T==35&&A==375000&&c==75000&&u==220000),"major parameters");
        B=up(L(T+100)*A*A,T*u)-(u*(3*T+400))/(4*(100+T));
        K=(A*A*100)/T+(u*u*T)/(4*(100+T));
        need(B<6*G&&K-u*u/4>=80000000000LL,"denominator");
    }
    // Paired positive comparison near x=1/2. The core starts at -B.
    I pair_bound(I a,I b)const{
        I v=0;
        need(a>=-292000&&b<=2048*G&&a<=b,"pair core");
        if(a<=309910){
            const I q=max(I(0),max(a-9910,8990-b));
            const I sq=I(190980)*190980+q*q;
            I t=0;
            for(I d=(1<<20);d;d/=2)if((t+d)*(t+d)<=sq)t+=d;
            v=up(L(G)*H,t+8990-56000);
        }
        auto at=[&](I l,I r,I z){
            if(a<=r&&b>=l)v=max(v,up(L(G)*H,max(a,l)-z));
        };
        at(308990,910000,113000);
        at(910000,1550000,530000);
        at(1550000,3100000,910000);
        at(3100000,6600000,1410000);
        at(6600000,2048*G,1050000);
        return v;
    }
    I endpoint(I y) const {
        if(u==0){need(y>=64*G,"pair high");return up(L(G)*H,y-1050000);}
        y-=shift;
        return up(L(H)*G*max(I(0),y+B),L(y)*(y-u)+K);
    }
    I interval(I a,I b) const {
        if(u==0)return pair_bound(a,b);
        const I p=max(a,min(b,u/2+shift))-shift;
        const I v=max(endpoint(a),endpoint(b));
        return v+up(L(v)*(b-a)*(b-a),L(4)*(L(p)*(p-u)+K));
    }
};

// For |i|<|j| and i,j of different parity enclose
// s*(2*kappa+2*(x-i)*(x-j)) on the whole box, plus/minus 1e-5.
struct Box {
    I l,r,s;
    Box(I a,I b,I sign):l(a),r(b),s(sign){
        need(0<=l&&l<=r&&r<=500010&&(s==1||s==-1),"box");
    }
    // Call fn(lower,upper,abs(j-i)) whenever the enclosure meets [y0,y1].
    template<class Func> void chords(I y0,I y1,Func fn)const{
        need(-12*G<=y0&&y0<=y1&&y1<=I(1<<26)*G,"energy range");
        const I m=max(I(12),y1/G+1);
        const I ql=2*l*l/G,qr=2*r*r/G;
        for(I t=1;t*t<=m+8;t++) for(I i:{t,-t}){
            for(I branch:{I(1),I(-1)}){
                if(branch<0&&y0>=0)continue;
                const I dir=(i>0?1:-1)*s*branch;
                for(I j=dir*(t+1);;j+=dir*2){
                    const I v=2*kappa+2*G*i*j;
                    const I a=s*(v-2*l*(i+j)+ql), b=s*(v-2*r*(i+j)+qr);
                    I low=min(a,b),high=max(a,b);
                    if(i+j==1&&l<G/2&&r>G/2){
                        I z=s*(v-G/2); low=min(low,z); high=max(high,z);
                    }
                    low-=12;high+=12;
                    if((branch>0&&low>y1)||(branch<0&&high<y0))break;
                    if(high>=y0&&low<=y1)fn(low,high,std::abs(i-j));
                }
            }
        }
    }
};

struct Layer{I a,b,f;}; // each layer extends the preceding one
static vector<Layer> layers(int mode,I P,I D,I C){
    vector<Layer> v;
    if(mode==0)v={{-500000,500000,H},{-G,G,40*H/100},{-3*G,4*G,19*H/100},{-6*G,8*G,12*H/100}};
    if(mode==1)v={{-750000,750000,H},{-2100000,2500000,45*H/100},{-6*G,8*G,20*H/100}};
    if(mode==3)v={
        {-170000,190000,H},{-240000,410000,64*H/100},
        {-300000,670000,46*H/100},{-350000,2180000,34*H/100},
        {-450000,2600000,20*H/100},{-6*G,8*G,12*H/100}};
    if(mode==2)v={{-6*G,6*G,H},{-6*G,8*G,35*H/100}};
    need(!v.empty(),"mode");
    for(I y=8;y<P;y*=2)v.push_back({-6*G,2*y*G,min(v.back().f,mode==3?72*H/(100*y):3*H/(2*y))});
    for(I y=P;y<2*D;y*=2)v.push_back({-6*G,2*y*G,up(C,y)});
    for(size_t j=1;j<v.size();j++){
        auto a=v[j-1], b=v[j];
        need(a.f>=b.f&&a.a>=b.a&&a.b<=b.b,"nested");
        if(b.b>6*G)need(L(b.f)*b.b<=L(H)*3*G,"3/t");
    }
    return v;
}
// Grid of increasing widths. A value at a bin boundary is also covered
// if we assign it to the bin starting at that boundary.
struct Grid{
    vector<I> y;
    int a,b,c,d,e,f,n;
    Grid(I D):y{0}{
        auto extend=[&](I to,I step){
            while(y.back()<min(2*D+64,to)*G)y.push_back(y.back()+step);
            return int(y.size()-1);
        };
        a=extend(32768,G/16);b=extend(65536,G/4);
        c=extend(131072,G);d=extend(262144,2*G);
        e=extend(524288,4*G);f=extend(2097152,8*G);
        n=extend(2*D+64,16*G);
    }
    int locate(I r)const{
        if(r<0)return 0;
        if(r>=y.back())return n-1;
        if(r<32768*G)return int(r/(G/16));
        if(r<65536*G)return a+int((r-32768*G)/(G/4));
        if(r<131072*G)return b+int((r-65536*G)/G);
        if(r<262144*G)return c+int((r-131072*G)/(2*G));
        if(r<524288*G)return d+int((r-262144*G)/(4*G));
        if(r<2097152*G)return e+int((r-524288*G)/(8*G));
        return f+int((r-2097152*G)/(16*G));
    }
};

// Sparse table for inclusive range maxima
template<class V> struct RMQ{
    vector<vector<V>> a;
    void build(const vector<V>& v){
        int n=int(v.size());
        int m=std::__lg(n);
        a.resize(m+1);
        a[0]=v;
        for(int j=1;j<=m;j++){
            int b=1<<(j-1);
            a[j].resize(n-2*b+1);
            for(int i=0;i<=n-2*b;i++)a[j][i]=max(a[j-1][i],a[j-1][i+b]);
        }
    }
    V get(int i,int k)const{
        int b=std::__lg(k+1-i);
        return max(a[b][i],a[b][k+1-(1<<b)]);
    }
};


// The high-energy test vector equals C/y for y>D, has one value per
// histogram bin on [P,D), and is at most the layer cake in the core.
// P,D are in unscaled units. C is in units H^-1.
struct Tail {
    I P,D,C;
    vector<Layer> phi;
    vector<I> limits, bounds;
    Tail(I p,I d0,int mode,Box box,const Major& m):P(p),D(d0),C((box.s>0?120:48)*H/100),phi(layers(mode,P,D,C)){
        need(P>=64&&P<=2048&&D>=131072&&D<=16777216&&P*200<=D,"cutoffs");
        need((P&(P-1))==0&&(D&(D-1))==0,"dyadic");
        need(box.s<0||D>=1048576,"positive cutoff");
        Grid h(D);
        const int n=h.n;
        for(int i=0;i<n;i++){
            need(h.locate(h.y[i])==i&&h.locate(h.y[i+1]-1)==i,"bin indexing");
        }
        vector<I> lo(n+1),hi(n+1), f(n);
        L total=0;
        box.chords((P-6)*G,2*D*G,[&](I a,I b,I ell){
            I w=up(191*H/1000,ell);
            total+=w;
            need(total<INT64_MAX,"histogram capacity");
            lo[h.locate(a)+1]+=w; hi[h.locate(b)+1]+=w;
        });
        for(int i=1;i<=n;i++){lo[i]+=lo[i-1];hi[i]+=hi[i-1];}
        auto mass=[&](I a,I b){return lo[h.locate(b)+1]-hi[h.locate(a)];};
        // Analytic bound on sum w/c for nominal centers c>Z, in H units.
        auto far=[&](I Z){
            I v=1;
            while((v+1)*(v+1)<=Z)v++;
            need(Z>=65536&&Z<=67108864,"tail range");
            return up(box.s>0?2*H:H/4,v);
        };
        I rem=up(L(201)*C*far(2*D),100*H);
        I high=0;
        int left=h.locate(P*G),right=h.locate(D*G);
        need(h.y[left]==P*G&&h.y[right]==D*G,"high grid");
        for(int i=left;i<right;i++){
            I a=h.y[i],b=h.y[i+1];
            L sum=L(rem)*H;
            for(int j=0;j<int(phi.size());j++){
                auto r=phi[j];
                I df=r.f-(j+1<int(phi.size())?phi[j+1].f:0);
                sum+=L(df)*mass(a+r.a,b+r.b);
            }
            I q=up(sum,H);
            f[i]=up(L(1003)*m.endpoint(a)*q,L(1000)*H);
            // f is in H units. Account for the scaling of the factors.
            high=max(high,up(L(f[i])*b,G));
        }
        need(high<=C,"high envelope");
        limits={G/2,G,2*G,8*G,32*G};
        if(P>128)limits.push_back(128*G);
        if(P>256)limits.push_back(P/2*G);
        limits.push_back(P*G);
        RMQ<I> tab;
        tab.build(f);
        vector<L> sums(limits.size());
        rem=up(L(101)*C*far(D-7),100*H);
        box.chords(0,(D+P)*G,[&](I a,I b,I ell){
            I w=up(191*H/1000,ell);
            for(int j=0;j<int(limits.size());j++){
                I da=limits[j],c=max(a-da,P*G),d=min(b+da,D*G-1);
                if(c>d)continue;
                int p=h.locate(c),q=h.locate(d);
                sums[j]+=L(w)*tab.get(p,q);
            }
        });
        std::cout<<"Tail "<<box.l<<".."<<box.r<<" s="<<box.s<<" u="<<m.u
                 <<" mode="<<mode<<" P="<<P<<" D="<<D<<" peak(yf)*1e6="<<up(high,G)<<" feedback*1e9";
        for(L v:sums){
            I t=up(v+L(rem)*H,H);
            bounds.push_back(up(L(t)*W*F,H));
            std::cout<<" "<<up(L(t)*F,H);
        }
        std::cout<<std::endl;
    }
    I feedback(I x)const{
        for(int j=0;j<int(limits.size());j++)if(x<=limits[j])return bounds[j];
        throw std::logic_error("feedback index");
    }
    I envelope(I a,I b)const{
        for(auto e:phi)if(a>=e.a&&b<=e.b){
            need(e.f>=0&&e.f<=H,"envelope capacity");
            return I(e.f*L(F)/H); // between 0 and F
        }
        throw std::logic_error("envelope");
    }
};

// Exact upper operator in the bounded range. The iteration is only a search.
// A successful step checks the full supersolution inequality on every row.
struct Center{I a,b,w;};
struct Edge{int p,q; uint32_t w;};
struct Row{size_t pos;I m,tail,cap;};
static bool core(const Tail& tail,Box box,const Major& m,I step,I maxstep,int rounds){
    vector<I> y;
    for(I a=m.shift-m.B;a<tail.P*G;){
        y.push_back(a);
        a+=min(maxstep,max(step,step*std::abs(a)/G));
    }
    int n=int(y.size()); y.push_back(tail.P*G);
    vector<Center> c;
    box.chords(-12*G,2*tail.P*G,[&](I a,I b,I ell){c.push_back({a,b,up(191*W/1000,ell)});});
    std::sort(c.begin(),c.end(),[](const Center& a,const Center& b){return a.a<b.a;});
    vector<Row> row(n+1);
    vector<Edge> e;
    vector<uint32_t> f(n);
    vector<I> g(n);
    for(int i=0;i<n;i++){
        I a=y[i],b=y[i+1];
        I m0=m.interval(a,b);
        I lim=tail.envelope(a,b);
        I rem=tail.feedback(max(std::abs(a),std::abs(b)));
        row[i]={e.size(),m0,rem,lim};
        I total=0;
        for(auto v:c){
            I l=v.a-b,r=v.b-a;
            if(l>y.back())break;
            if(r<y[0])continue;
            int p=max(0,int(std::upper_bound(y.begin(),y.end(),l)-y.begin())-1);
            int q=min(n-1,int(std::upper_bound(y.begin(),y.end(),r)-y.begin())-1);
            if(p>q)continue;
            need(v.w<=UINT32_MAX,"weight");
            e.push_back({p,q,uint32_t(v.w)});
            total+=v.w;
        }
        need(L(total)*F+rem<UINT64_MAX,"row capacity");
        f[i]=uint32_t(min(lim,up(L(m0)*F,10*H)));
    }
    row[n].pos=e.size();
    RMQ<uint32_t> tab;
    std::cout<<"Core "<<box.l<<".."<<box.r<<" grid "<<step<<","<<maxstep
             <<" n="<<n<<" edges="<<e.size()<<std::endl;
    for(int it=1;it<=rounds;it++){
        tab.build(f);
        I maxratio=0, norm=0,capratio=0;
        int peak=0,weak=0;
        for(int i=0;i<n;i++){
            U sum=U(row[i].tail);
            for(size_t j=row[i].pos;j<row[i+1].pos;j++){
                auto v=e[j];sum+=U(v.w)*tab.get(v.p,v.q);
            }
            g[i]=up(L(sum)*row[i].m,L(H)*W);
            need(0<f[i]&&f[i]<=F,"vector capacity");
            // Diagonal cost per sign, with the weight on |y| rounded up.
            I d=max(std::abs(y[i]),std::abs(y[i+1]));
            I penalty=m.shift ? 200*(G+d) : (box.s>0?17050:3050)*G+2050*d;
            I bn=up(L(row[i].m)*penalty,L(G)*H);
            I rat=up(L(G)*g[i],f[i])+bn;
            // This update only affects the search for the next vector.
            g[i]+=up(L(bn)*f[i],G);
            if(rat>maxratio){maxratio=rat;peak=i;}
            I crat=up(L(G)*f[i],row[i].cap);
            if(crat>capratio){capratio=crat;weak=i;}
            norm=max(norm,g[i]);
        }
        if((maxratio<=999900&&capratio<=G)||it==rounds||it%10==0){
            std::cout<<" round "<<it<<" factor*1e6="<<maxratio<<" near "<<y[peak]
                     <<" cap*1e6="<<capratio<<" near "<<y[weak]<<" norm*1e9="<<norm<<std::endl;
        }
        if(maxratio<=999900&&capratio<=G){
#ifdef PRINT_VECTOR
            std::cout<<"vector";
            for(auto a:f)std::cout<<" "<<a;
            std::cout<<std::endl;
#endif
            return true;
        }
        for(int i=0;i<n;i++)f[i]=uint32_t((f[i]+up(L(g[i])*F,norm)+1)/2);
    }
    return false;
}


// Bounds of the x boxes (microunits), sign, u (microunits, 0 for A3p),
// layer mode, P, D, mesh at zero and maximum mesh (microunits),
// optional box subdivision length (microunits).
struct Spec{I a,b,s,u;int mode;I p,d,step,maxstep,inc;};
static const Spec cases[]={
    {0,10010,-1,40900,0,512,2097152,850,100000,751},
    {9990,90001,-1,40900,0,256,1048576,2000,100000,5002},
    {89999,200001,-1,65000,2,64,262144,10000,400000,55001},
    {199999,300001,-1,120000,2,64,262144,10000,400000,100002},
    {299999,400001,-1,160000,2,64,262144,10000,400000,100002},
    {399999,500003,-1,180000,2,64,262144,10000,400000,100004},
    {0,25006,1,220000,1,512,1048576,3500,400000,12504},
    {24994,125001,1,220000,2,256,1048576,5000,400000,33336},
    {124999,250001,1,220000,2,512,1048576,5000,400000,41668},
    {249999,350001,1,185000,1,512,1048576,4000,400000,25001},
    {349999,400001,1,185000,1,512,1048576,4000,400000,16668},
    {399999,425001,1,180900,1,256,1048576,5000,400000,12501},
    {424999,450001,1,180900,1,512,1048576,4000,400000,8334},
    {449999,470001,1,180900,1,512,2097152,3000,300000,5001},
    {469999,480001,1,0,1,512,1048576,4000,400000,3334},
    {479999,485001,1,0,1,512,1048576,3000,400000,2501},
    {484999,490001,1,0,1,512,1048576,3000,400000,1668},
    {489999,493001,1,0,3,1024,4194304,1800,300000,1501},
    {492999,495001,1,0,3,1024,4194304,1800,300000,1001},
    {494999,497001,1,0,3,1024,4194304,1100,220000,501},
    {496999,499001,1,0,3,2048,8388608,1000,200000,668},
    {498999,499601,1,0,3,2048,8388608,1000,200000,602},
    {499599,500003,1,0,3,2048,8388608,1000,200000,404},
};

static bool gap_ok(const Spec& r){
    auto ok=[&](I a,I b,I u){return a<=r.a&&r.b<=b&&r.u==u;};
    if(r.s>0)return ok(469900,500010,0)||ok(0,250100,220000)||ok(249900,400100,185000)
                     ||ok(399900,500010,180900)||ok(496900,500010,181200);
    return ok(0,90100,40900)||ok(89900,200100,65000)
        ||ok(199900,300100,120000)||ok(299900,400100,160000)
        ||ok(399900,500010,180000);
}

int main(){
    for(I shift : {150000,75000}){
        Box joint(0,10,1);
        Major m(shift==150000 ? 230000 : 220000,35,300000+shift,shift);
        std::cout<<"Junction shift "<<shift<<" microunits."<<std::endl;
        Tail tail(2048,8388608,2,joint,m);
        need(core(tail,joint,m,2000,400000,40),"origin chord comparison");
    }
    std::cout<<"Regular boxes."<<std::endl;
    for(I s:{-1,1}){
        I covered=-1,older=-1;
        int count=0;
        for(Spec r:cases)if(r.s==s){
            need(gap_ok(r)&&r.inc>0,"primary certificate range");
            Major m(r.u,s>0?36:92);
            Box group(r.a,r.b,s);
            Tail tail(r.p,r.d,r.mode,group,m);
            for(I j=r.a;j<r.b;j+=r.inc){
                I pad=r.a==0&&s<0?50:(r.a<30000?6:1);
                Box sub(max(r.a,j-pad),min(r.b,j+r.inc+pad),s);
                need((covered==-1?sub.l==0:sub.l+2<=covered&&sub.l*sub.l+105000<=covered*covered),"overlap");
                need(older<sub.l&&covered<sub.r,"increasing ends, no triple overlap");
                older=covered;
                need(core(tail,sub,m,r.step,r.maxstep,40),"failed chord comparison");
                covered=max(covered,sub.r);
                count++;
            }
        }
        need(covered>=500002&&count<=50,"coverage");
        std::cout<<"Sign "<<s<<" checked from zero through "<<covered
                 <<" microunits in "<<count<<" boxes."<<std::endl;
    }
    std::cout<<"Integer checks passed. Every factor is at most 9999/10000 including the diagonal margin."<<std::endl;
}
