// Numerical acceptance test for (L2). Ordered marks have nondecreasing d.
// Returns the index of the first prefix with a violation, or the count.
// A positive-semidefinite Green bound prunes complete subtrees.
#include <cmath>
#include <algorithm>
#include <vector>
#include <complex>
#include <cstdint>
using namespace std;
using Z=complex<double>;
using F=long double;
struct Search {
    int n,first;
    const Z *z;
    const double *d;
    vector<F> paircost,self,add,neg,largest;
    int64_t visited=0,near=0;
    F eps;
    Search(int n,const Z *z,const double *d,F eps=0):
        n(n),first(n),z(z),d(d),paircost(n*n),self(n),add(d,d+n),neg(n+1),largest(n+1),eps(eps){}
    void pairs(){
        for(int i=0;i<n;i++){
            F eta=fabs((F)z[i].imag()),r=eta/2;
            for(int j=0;j<n;j++)if(j!=i){
                F dx=F(z[i].real())-z[j].real();
                F dy=eta-fabs((F)z[j].imag());
                F r2=dx*dx+dy*dy;
                r=min(r,sqrt(r2)/3);
                if(j<i){
                    F y=F(z[i].imag())*z[j].imag();
                    F w=copysignl(log1pl(4*fabs(y)/r2),y);
                    paircost[i*n+j]=paircost[j*n+i]=w;
                    F cost=F(d[i])+d[j]+w;
                    if(fabs(cost)<1.e-9L)near++;
                    if(cost<eps)first=min(first,i);
                }
            }
            self[i]=logl(2*eta/r)+1.e-10L;
        }
        for(int i=n-1;i>=0;i--){
            largest[i]=max(largest[i+1],self[i]);
            neg[i]=neg[i+1]+min(F(0),d[i]-self[i]);
        }
    }
    void visit(int from,F cost,F cheap=0){
        visited++;
        F tol=max(eps,1.e-9L);
        if(cheap+neg[from]>tol)return;
        // Every admissible extension satisfies cheap + sum(d_j-self_j) <= 0.
        int limit=first;
        while(limit>from && cheap+neg[from]+d[limit-1]-largest[from]>tol)limit--;
        if(limit==from)return;
        F lb=cost, mid=.25L*cheap+.75L*cost;
        for(int j=from;j<limit;j++){
            lb+=min(F(0),add[j]-self[j]);
            mid+=min(F(0),.5L*(d[j]+add[j])-self[j]);
        }
        if(max(lb,mid)>tol)return;
        for(int i=from;i<first;i++){
            if(i>=limit||cheap+neg[i]+d[i]-largest[i]>tol)break;
            F w=cheap+d[i]-self[i];
            if(w+neg[i+1]>tol)continue;
            F v=cost+add[i];
            if(fabs(v)<1.e-9L)near++;
            if(v<eps){first=i;break;}
            for(int j=i+1;j<first;j++)add[j]+=paircost[i*n+j];
            visit(i+1,v,w);
            for(int j=i+1;j<first;j++)add[j]-=paircost[i*n+j];
        }
    }
};
extern "C" void feasible(int batches,const int64_t *offset,const Z *alpha,const double *d,
                         int64_t *results,double eps){
    for(int b=0;b<batches;b++){
        int64_t a=offset[b],len=offset[b+1]-a;
        Search s(len,alpha+a,d+a,eps);
        s.pairs();
        results[4*b]=s.first;
        s.visit(0,0.);
        results[4*b+1]=s.first;
        results[4*b+2]=s.visited;
        results[4*b+3]=s.near;
    }
}
