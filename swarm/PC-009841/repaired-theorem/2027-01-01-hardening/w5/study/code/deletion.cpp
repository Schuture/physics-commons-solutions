// Direct fixed-sector photon sampling for the numerical experiment only.
// Retain the state in Sym^q(C^K).  This exponential reference method is
// suitable for small active counts and needs neither a click cap nor a fit.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>
using z=std::complex<double>;
using index64=std::int64_t;
template<int K>
struct Sector {
  using V=std::array<z,K>;
  using Int=std::array<int,K>;
  int n;
  std::vector<std::array<index64,K+1>> choose;
  std::vector<double> wt;
  explicit Sector(int N):n(N),choose(n+K+2),wt(n+2) {
    for(int i=0;i<=n+K;i++) {
      choose[i][0]=1;
      for(int j=1;j<=K;j++)
        choose[i][j]=i?choose[i-1][j-1]+choose[i-1][j]:0;
    }
    for(int i=1;i<=n+1;i++) wt[i]=std::sqrt(i);
  }
  index64 dim(int q) const { return choose[q+K-1][K-1]; }
  // Stars and bars, colexicographic rank of the K-1 separators.
  template<int J,typename F>
  void visit(int rem,Int& r,F& f) const {
    if constexpr(J==0) { r[0]=rem; f(r); }
    else for(int x=0;x<=rem;x++) {r[J]=rem-x;visit<J-1>(x,r,f);}
  }
  int sample(int m,const z* U,const double* unif,int* out,double &drift) const {
    if(dim(n)>24000000) return 1; // recorded as memory guard, never silently retry
    if(n==0) return 0;
    std::vector<z> v(dim(n)),b(dim(n-1));
    std::vector<double> fact(n+1),prob(m);
    fact[0]=1.;
    for(int i=2;i<=n;i+=2)fact[i]=fact[i-2]*wt[i-1]/wt[i];
    Int r{};
    index64 idx=0;
    double size=0;
    auto init=[&](const Int& a) {
      double x=1.;
      for(int i=0;i<K;i++) x*=fact[a[i]];
      v[idx++]=x;
      size+=x*x;
    };
    visit<K-1>(n,r,init);
    if(idx!=dim(n))return -1;
    for(auto &x:v)x/=std::sqrt(size);
    for(int q=n;q>=1;q--) {
      // Create the K annihilated states, one coefficient at a time.
      auto cols=[&](const Int &a) {
        V row;
        int sum=0;
        index64 rank=0;
        for(int j=0;j<K-1;j++){
          sum+=a[j]; rank+=choose[sum+j][j+1];
        }
        row[K-1]=wt[1+a[K-1]]*v[rank];
        for(int j=K-2;j>=0;j--) {
          rank+=choose[sum+j][j];
          row[j]=wt[1+a[j]]*v[rank];
          sum-=a[j];
        }
        return row;
      };
      std::array<V,K> gram{};
      auto one_body=[&](const Int& a){
        auto row=cols(a);
        for(int i=0;i<K;i++)for(int j=0;j<=i;j++)
          gram[i][j]+=row[i]*std::conj(row[j]);
      };
      visit<K-1>(q-1,r,one_body);
      double total=0.;
      for(int l=0;l<m;l++){
        double x=0.;
        for(int i=0;i<K;i++) for(int j=0;j<=i;j++)
          x+=(i==j?1.:2.)*std::real(gram[i][j]*U[l*K+i]*std::conj(U[l*K+j]));
        if(x < -1e-10) return -2;
        prob[l]=std::max(0.,x); total+=prob[l];
      }
      drift=std::max(drift,std::abs(total/q-1.));
      double threshold=unif[q-1]*total;
      int l=0;
      while(l+1<m && threshold>=prob[l])threshold-=prob[l++];
      out[q-1]=l;
      double scale=1/std::sqrt(prob[l]);
      idx=0;
      auto remove=[&](const Int& a){
        auto row=cols(a);
        z x=0.;
        for(int i=0;i<K;i++)x+=U[l*K+i]*row[i];
        b[idx++]=x*scale;
      };
      visit<K-1>(q-1,r,remove);
      std::swap(b,v);
    }
    return 0;
  }
};
extern "C" int photon(int n,int k,int m,const z *u,const double *rng,int *record,double *err) {
   if(n<0 || n%2 || n>512)return 2;
   switch(k) {
#define ONE(k) case k: return Sector<k>(n).sample(m,u,rng,record,*err)
   ONE(1); ONE(2); ONE(3); ONE(4); ONE(5); ONE(6); ONE(8);
   default: return -3;
#undef ONE
   }
}
