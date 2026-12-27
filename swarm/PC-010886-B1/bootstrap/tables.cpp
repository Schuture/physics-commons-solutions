// Approximate table construction for the candidate search only.
// Build g++ -std=gnu++17 -fPIC -O3 -mavx2 -mfma -ffp-contract=off
//       -shared tables.cpp -lquadmath -o "$TMPDIR/tables.so"
// There is no role for this file in certifying the final answer.
#include <immintrin.h>
#include <quadmath.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cassert>
using namespace std;
using v4=__m256d;
using Q=__float128;
struct D {
    v4 h,l;
    D():h(_mm256_setzero_pd()),l(_mm256_setzero_pd()){}
    D(v4 a,v4 b):h(a),l(b){}
    explicit D(Q a):h(_mm256_set1_pd(double(a))),l(_mm256_set1_pd(double(a-double(a)))){}
};
inline D reduced(v4 a,v4 b) {
    v4 x=a+b;
    return D(x,(a-x)+b);
}
inline D operator+(D a,D b) {
    v4 z=a.h+b.h, e=z-a.h;
    return reduced(z,((a.h-(z-e))+(b.h-e))+(a.l+b.l));
}
inline D operator-(D a,D b) {return a+D(-b.h,-b.l);}
inline D operator*(D a,D b) {
    v4 z=a.h*b.h,e=_mm256_fmsub_pd(a.h,b.h,z);
    return reduced(z,e+(a.l*b.h+a.h*b.l));
}
inline D operator*(D a,v4 b) {
    v4 z=a.h*b,e=_mm256_fmsub_pd(a.h,b,z);
    return reduced(z,e+a.l*b);
}
inline D operator/(D a,D b) {
    v4 z=a.h/b.h;
    return reduced(z,((_mm256_fnmadd_pd(z,b.h,a.h)+a.l)-z*b.l)/b.h);
}
D load_site(int m,const long double*d) {
    alignas(32) double x[4],y[4];
    for(int j=0;j<4;j++) {
        auto a=d[min(m-1,j)];
        x[j]=a;
        y[j]=a-x[j];
    }
    return D(_mm256_load_pd(x),_mm256_load_pd(y));
}
void store_values(int n,int j,int k,int dim,double *out,const vector<D> &sum,D scale) {
    alignas(32) double x[4],y[4];
    for(int i=0;i<dim;i++){
        D z=sum[i]*scale;
        _mm256_store_pd(x,z.h);_mm256_store_pd(y,z.l);
        for(int b=0;b<min(4,n-j);b++){
            out[(j+b)*dim+i]=x[b];
            out[(n+j+b)*dim+i]=y[b];
        }
    }
}
struct Target {int source;D a,b;};
using V=vector<Q>;
V mul(const V&t){
    V u(t.size()+1);
    for(int i=0;i<(int)t.size();i++){
        Q a=t[i]/Q(2*i+1);
        if(i>0)u[i-1]+=a*i;
        u[i+1]+=a*(i+1);
    }
    return u;
}
V step(const V&t,const V&s){
    V y=mul(t);
    for(size_t i=0;i<y.size();i++)y[i]=2*y[i]-(i<s.size()?s[i]:Q(0));
    return y;
}
// The two linear coefficients in D_b(d)P_i. One-time initialization.
struct Table {
    int top;
    vector<vector<vector<Target>>> rules;
    Table(int top,int M):top(top),rules(M+1,vector<vector<Target>>(top+1)){
        for(int i=0;i<=top;i+=2) {
            V p(i+1);p[i]=1;
            V a=p,b=mul(p),x(1),y=mul(p);
            for(auto &v:y)v*=i;
            if(i)y[i-1]-=i;
            for(int n=2;n<=2*M;n++) {
                auto c=step(b,a),z=step(y,x);
                a.swap(b);b.swap(c);x.swap(y);y.swap(z);
                if(n%2)continue;
                for(int j=max(0,i-n);j<=min(i+n,top);j+=2)
                    rules[n/2][j].push_back({i,D(4*b[j]+(i==j?2:0)),D(4*y[j])});
            }
        }
    }
};
struct Taylor {
    int k;
    vector<D> h,inv,power,shift;
    D root;
    Taylor(int k,Q p):k(k),h(max(256,k+1)),inv(k+1),power(k+1),shift(k+1),
                      root(Q(1)/sqrtq(2)){
        h[0]=D(1);
        for(int i=1;i<(int)h.size();i++)h[i]=h[i-1]*D(Q(2*i-1)/Q(2*i));
        for(int i=0;i<=k;i++){inv[i]=D(Q(1)/Q(i+1));shift[i]=D(p/2+i);}
    }
    void series(D* F,D s){
        D y=s*root;
        F[0]=D(1);
        for(int i=0;i<k;i++){
            D u;
            for(int j=1;j<=i;j++)u=u+h[j]*F[i-j];
            F[i+1]=((y-shift[i])*F[i]+y*u)*inv[i];
        }
    }
    void add(vector<D>&sum,D w,D d,int b){
        D S[64],T[64];
        assert(k<64);
        series(S,d+D(b));series(T,d-D(b));
        int i=0;
        for(int n=1;n<=k;n+=2)for(int m=n/2+1;m<=n;m++){
            D v=S[m]*T[n-m];
            if(b>0)v=v+S[n-m]*T[m];
            sum[i]=sum[i]+w*v;i++;
        }
    }
};
extern "C" void block(int n,int k,int l,int M,int p,const long double*d,double*out){
    int last=l+2*M;
    static Table tbl(128,31);
    assert(k<=53&&M<=31&&last<=128&&n>0);
    Taylor H(k,Q(p)/1000000);
    int width=last+1,dim=(k+1)*(k+3)/8;
    Q q0=17-12*sqrtq(2);
    vector<D> rad(M+1);
    Q rt=1;
    for(auto &z:rad){z=D(rt);rt*=q0;}
    vector<D> coeff((M+1)*width);
    for(int j=0;j<n;j+=4){
        D X=load_site(n-j,d+j);
        coeff[l]=D(1);
        vector<D> sum(dim);
        for(int m=0;m<=M;m++){
            D Y=X+D(2*m);
            for(int a=max(0,l-2*m);a<=l+2*m&&m>0;a+=2){
                D t;
                for(int u=0;u<m;u++){
                    D Z=X+D(2*u);
                    for(auto &rule:tbl.rules[m-u][a]){
                        if(abs(rule.source-l)>2*u)continue;
                        t=t+(Z*rule.a+rule.b)*coeff[u*width+rule.source];
                    }
                }
                coeff[m*width+a]=t/(D(4*m)*X+D(2*m*(2*m-3)+a*(a+1)-l*(l+1)));
            }
            for(int b=0;b<=l+2*m;b+=2){
                D w;
                for(int a=max(b,l-2*m);a<=l+2*m;a+=2)
                    w=w+coeff[m*width+a]*(H.h[(a+b)/2]*H.h[(a-b)/2]);
                H.add(sum,rad[m]*w,Y,b);
            }
        }
        D scale(1),t=D(4)/(X+D(4));
        for(int j=0;j<k;j++)scale=scale*t;
        store_values(n,j,k,dim,out,sum,scale);
    }
}
extern "C" void apply(int n,int k,const double*h,const double*l,const double*w,long double*out){
    // w is k by k rounded doubles. Only the sums need the extra digits.
    vector<D> accum((k+3)/4);
    for(int j=0;j<n;j++){
        fill(accum.begin(),accum.end(),D());
        for(int i=0;i<k;i++){
            D a(_mm256_set1_pd(h[j*k+i]),_mm256_set1_pd(l[j*k+i]));
            for(int p=0;p<k;p+=4)
                accum[p/4]=accum[p/4]+a*_mm256_loadu_pd(w+i*((k+3)/4*4)+p);
        }
        for(int p=0;p<k;p++)out[j*k+p]=(long double)accum[p/4].h[p%4]+accum[p/4].l[p%4];
    }
}


// Large spin chart, with scaled series from y=(4/d)(d+b)/sqrt(2)
// and scale=4/d.
static void scaled(Taylor &H,D*F,D y,D scale){
    F[0]=D(1);
    for(int m=0;m<H.k;m++){
        D s;
        for(int j=1;j<=m;j++)s=s+H.h[j]*H.power[j]*F[m-j];
        F[m+1]=((y-H.shift[m]*scale)*F[m]+y*s)*H.inv[m];
    }
}
extern "C" void large(int k,int p,const long double*q,const long double*x,
               const long double*nodes,const long double*weights,double*out){
    assert(k<=53);
    int dim=(k+1)*(k+3)/8;
    Taylor H(k,Q(p)/1000000);
    for(int j=0;j<=k;j++) for(int u=0;u<=k;u+=4){
        D X=load_site(k+1-u,x+u);
        D scale=D(4*q[j])*X;
        H.power[0]=D(1);for(int a=1;a<=k;a++)H.power[a]=H.power[a-1]*scale;
        vector<D> sum(dim);
        for(int b=0;b<=(k/2);b++){
            D T[64],S[64];
            D y=X*D(nodes[b]);
            scaled(H,S,D(4)*H.root*(D(1)+y),scale);
            scaled(H,T,D(4)*H.root*(D(1)-y),scale);
            D w(weights[b*(k+1)+j]);
            int i=0;
            for(int n=1;n<=k;n+=2)for(int m=n/2+1;m<=n;m++){
                D v=S[m]*T[n-m]+S[n-m]*T[m];
                sum[i]=sum[i]+w*(H.power[k-n]*v);i++;
            }
        }
        int n=(k+1)*(k+1),a=j*(k+1)+u;
        // No overrun of a row with an odd number of pairs.
        alignas(32) double xx[4],yy[4];
        for(int i=0;i<dim;i++){
            _mm256_store_pd(xx,sum[i].h);_mm256_store_pd(yy,sum[i].l);
            for(int z=0;z<min(4,k+1-u);z++){
                out[(a+z)*dim+i]=xx[z];
                out[(n+a+z)*dim+i]=yy[z];
            }
        }
    }
}

