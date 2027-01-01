// Numerical design only. Endpoint matching and its real Jacobian for the
// piecewise linear record. The proof uses separate Python ball calculations.
#include <cmath>
#include <complex>
#include <vector>
using C=std::complex<double>;
struct V{C a,b;};
struct M{C a,b,c,d;};
static inline M add(M a,M b){return {a.a+b.a,a.b+b.b,a.c+b.c,a.d+b.d};}
static inline M mul(M m,M n){
    return {m.a*n.a+m.b*n.c,m.a*n.b+m.b*n.d,m.c*n.a+m.d*n.c,m.c*n.b+m.d*n.d};}
static inline M adj(M m){return {m.d,-m.b,-m.c,m.a};}
static inline M scale(M m,double d){return {m.a*d,m.b*d,m.c*d,m.d*d};}
static inline M gen(C p,C q){return {p,q,-std::conj(q),-p};}
static inline V apply(M m,V v){return {m.a*v.a+m.b*v.b,m.c*v.a+m.d*v.b};}
constexpr M ident{1.,0.,0.,1.};
struct Step{
    M sum[5]{};
    Step(C z,C q,C r,double dt,int deg) {
        M U[5]{},V[5]{},T[5]{};
        M A=gen(C(0,-dt)*z,dt*q),B=gen(0.,dt*(r-q));
        M dx=gen(0.,dt),dy=gen(0.,C(0.,dt));
        V[0]=sum[0]=ident;
        for(int j=1;j<=deg;j++){
            for(int a=0;a<5;a++)T[a]=add(mul(A,V[a]),mul(B,U[a]));
            M delta=add(V[0],scale(U[0],-1.));
            T[1]=add(T[1],mul(dx,delta));T[2]=add(T[2],mul(dy,delta));
            T[3]=add(T[3],mul(dx,U[0]));T[4]=add(T[4],mul(dy,U[0]));
            for(int a=0;a<5;a++){
                U[a]=V[a];V[a]=scale(T[a],1./j);sum[a]=add(sum[a],V[a]);
            }
        }
    }
};
extern "C" void shoot(int n,int m,const C*z,const C*left,const C*right,
  const int*cuts,const C*q,double h,int deg,C*Y,C*J){
    int p=2*(m+1);
    for(int i=0;i<n;i++){
        std::vector<Step> steps;
        steps.reserve(m);
        for(int j=0;j<m;j++)steps.emplace_back(z[i],q[j],q[j+1],h,deg);
        for(int side=0;side<2;side++){
            int c=cuts[i],count=side?m-c:c;
            V v=side?V{0.,right[i]}:V{left[i],0.};
            std::vector<V> values;
            for(int j=0;j<count;j++){
                values.push_back(v);
                M a=steps[side?m-1-j:j].sum[0];
                v=apply(side?adj(a):a,v);
            }
            Y[2*i]+=v.a;Y[2*i+1]+=v.b;
            M t=ident;
            for(int j=count-1;j>=0;j--){
                int k=side?m-1-j:j;
                auto a=steps[k].sum;
                for(int d=0;d<4;d++){
                    M w=a[d+1];
                    V dv=apply(t,apply(side?adj(w):w,values[j]));
                    J[2*i*p+2*k+d]+=dv.a;J[(2*i+1)*p+2*k+d]+=dv.b;
                }
                t=mul(t,side?adj(a[0]):a[0]);
            }
        }
    }
}

