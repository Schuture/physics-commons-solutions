// Squared norm in the exact support h, without the scalar normalizer (k/2)_N/N!.
// Enumerate positive multiplicities and sum squared pair moments. Cache failures
// and zeros identically. n<=18, width chosen to encode all needed multiplicities.
#include <complex>
#include <unordered_map>
#include <cstdint>
#include <array>
using Z=std::complex<double>;
using Id=std::uint64_t;
struct Sum{
    int h,n,width;
    unsigned mask;
    const Z* A;
    std::array<double,19> fact;
    std::unordered_map<Id,Z> memo;
    explicit Sum(int d,int n0,const Z* B):h(d),n(n0),width(1),A(B){
        fact[0]=1;
        for(int i=1;i<=n;i++)fact[i]=i*fact[i-1];
        while((1u<<width)<=unsigned(n-h+1))width++;
        mask=(1u<<width)-1;
        memo[0]=1.;
    }
    Z pair(Id x){
        auto it=memo.find(x);
        if(it!=memo.end()) return it->second;
        int i=__builtin_ctzll(x)/width;
        x-=Id(1)<<(i*width);
        Z val=0.;
        for(Id left=x;left;){
            int j=__builtin_ctzll(left)/width;
            auto a=(left>>(j*width))&mask;
            left-=a<<(j*width);
            val+=double(a)*A[i*h+j]*pair(x-(Id(1)<<(j*width)));
        }
        return memo[x+(Id(1)<<(i*width))]=val;
    }
    double rec(int i,int rem,Id x,double w){
        if(i==h-1)return std::norm(pair(x+(Id(rem)<<(i*width))))*w/fact[rem];
        double res=0;
        for(int a=1;a<=rem-h+i+1;a++)
            res+=rec(i+1,rem-a,x+(Id(a)<<(i*width)),w/fact[a]);
        return res;
    }
};
extern "C" double sector(int h,int n,const Z*A){
    if(h<1 || h>n || n%2 || n>18) return -1.;
    Sum s(h,n,A);
    if(s.width*h>64)return -1.;
    return s.rec(0,n,0,1.);
}
