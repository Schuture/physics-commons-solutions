// Integer enclosure of all real shifts. Inputs are lower endpoints in units
// of 2^-29 with width one last place. Table tau[k] = floor(2^24 log(1+k/2^13)).
// Returned shifts use denominator 2^25. No floating point operations.
#include <cstdint>
#include <algorithm>
#include <cstdlib>
using i64 = std::int64_t;
using u64 = std::uint64_t;
constexpr int B=13,Z=1<<B, NC=12;
inline i64 square(i64 x){return x*x;}
struct Interval {i64 lo,hi;};
inline int bin(u64 x,int &b) {
    b=63-__builtin_clzll(x);
    return int((b>=B? (x>>(b-B)):(x<<(B-b))))-Z;
}
inline Interval logarithm(i64 lo,i64 hi,const i64 *table) {
    int b,d,k=bin(lo,b),j=bin(hi,d);
    return {b*table[Z]+table[k],d*(table[Z]+1)+table[j+1]+1};
}
extern "C" int shifts(int n,const i64 *xs,const i64 *ys,const std::int8_t *signs,
                      const i64 *table,i64 *out) {
    if(n<1||n>65536||table[0]!=0||table[Z]>(1LL<<24))return 1;
    for(int i=0;i<Z;i++)if(table[i]>=table[i+1])return 1;
    for(int j=0;j<n;j++){
        if(xs[j]<-(1LL<<29)||xs[j]>(1LL<<29)||ys[j]<=0||ys[j]>(5LL<<27))return 1;
        for(int k=0;k<NC;k++)if(std::abs(int(signs[NC*j+k]))!=1)return 1;
    }
    std::fill(out,out+2*NC*n,i64(0));
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        const i64 dx=std::abs(xs[i]-xs[j]),dy=std::abs(ys[i]-ys[j]),sy=ys[i]+ys[j];
        const i64 L=square(std::max(i64(0),dx-1)),U=square(dx+1);
        const i64 den=L+square(std::max(i64(0),dy-1));
        if(!den)return 2;
        Interval p=logarithm(den,U+square(dy+1),table);
        Interval q=logarithm(L+square(sy),U+square(sy+2),table);
        const i64 a=q.lo-p.hi,b=q.hi-p.lo;
        for(int k=0;k<NC;k++){
            // H_i = sum_{j != i} sign_j G_ij, with G=log(abs(image/direct)).
            auto x=out+2*(i*NC+k),y=out+2*(j*NC+k);
            const bool si=(signs[i*NC+k]>0),sj=(signs[j*NC+k]>0);
            x[0]+=sj?a:-b;x[1]+=sj?b:-a;
            y[0]+=si?a:-b;y[1]+=si?b:-a;
        }
    }
    return 0;
}
