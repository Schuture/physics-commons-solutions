// Optional fast version of the two integer loops in verify.py.
// Requires the open-source Boost.Multiprecision header. No floating point.
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
using boost::multiprecision::cpp_int;

namespace {
const unsigned bits=220;
const cpp_int scale=cpp_int(1)<<bits;

cpp_int shift(const cpp_int& x,unsigned n){
    if(x<0)return -(((-x-1)>>n)+1);
    return x>>n;
}

struct Mat{
    cpp_int a,b,c,d,r;
    int count;
    cpp_int largest()const{
        return std::max<cpp_int>(std::max<cpp_int>(abs(a),abs(b)),std::max<cpp_int>(abs(c),abs(d)));
    }
};

// Positive normalized partial Taylor sums. Base 2^48, low digit first.
// Each is below 2^221, so multiplying by |t|<=2^29 fits six digits.
// q is floor((t*z)/((j*(j+-1))*2^34)) in absolute value, with negative
// inputs rounded toward -infinity by adding denominator-1 first.
using U=std::uint64_t;
using W=__uint128_t;
constexpr U mask=(U(1)<<48)-1, hi=U(1)<<28;
struct Digits{
    U x[5]={0,0,0,0,hi};
    cpp_int value()const{
        cpp_int y=x[4];
        for(int i=3;i>=0;--i){y<<=48;y+=x[i];}
        return y;
    }
    // d<2^11. In long division, each 48-bit digit joined to the
    // remainder forms an integer below 2^59, fitting in U.
    template<unsigned d>
    inline void step(U t,bool neg){
        U y[6];
        W s=neg?((U(d)<<34)-1):0;
        for(int i=0;i<5;i++){
            s+=W(t)*x[i];
            y[i]=U(s)&mask;s>>=48;
        }
        y[5]=U(s);
        U rem=0;
        for(int i=4;i>=0;i--){
            U a=(rem<<48)|((y[i]>>34)|((y[i+1]<<14)&mask));
            x[i]=a/d;rem=a%d;
        }
        if(!neg){
            U carry=0;
            for(int i=0;i<4;i++){
                U w=x[i]+carry;
                x[i]=(-w)&mask;carry=(w!=0);
            }
            x[4]=hi-x[4]-carry;
        }else x[4]+=hi;
    }
};
template<unsigned j>
inline void series(Digits& c,Digits& s,U t,bool neg){
    c.step<j*(j-1)>(t,neg);s.step<j*(j+1)>(t,neg);
    if constexpr(j>2)series<j-2>(c,s,t,neg);
}
Mat layer(long long t){
    if(std::abs(t)>(1LL<<29))throw std::runtime_error("invalid energy");
    Digits C,H;
    series<36>(C,H,std::abs(t),t<0);
    cpp_int c=C.value(),b=H.value()>>3;
    return {c,b,shift(-t*b,28),c,10,0};
}

Mat compose(const Mat& l,const Mat& r){
    Mat a;
    a.a=shift(r.a*l.a+r.b*l.c,bits);
    a.b=shift(r.a*l.b+r.b*l.d,bits);
    a.c=shift(r.c*l.a+r.d*l.c,bits);
    a.d=shift(r.c*l.b+r.d*l.d,bits);
    a.r=2+((r.r*l.largest()+l.r*r.largest()+l.r*r.r)>>(bits-1));
    if(abs(a.b)<=a.r)throw std::runtime_error("ambiguous sign");
    a.count=l.count+r.count;
    if(bool(a.count&1)!=(a.b<0))a.count++;
    return a;
}

Mat transfer(size_t n,const int *data,int E){
    if(n==1)return layer(static_cast<long long>(E)-data[0]);
    size_t k=1;
    while(k*2<n)k*=2;
    // Same binary tree as adjacent pairing with an odd last element carried.
    return compose(transfer(k,data,E),transfer(n-k,data+k,E));
}
}

extern "C" int endpoint_int(int n,const int *data,int E, char *out,int maxlen){
    try{
        if(n<1||n>10000000)return 1;
        Mat a=transfer(n,data,E);
        cpp_int tr=a.a+a.d;
        cpp_int margin=abs(tr)-2*(a.r+scale);
        if(margin<=0)return 2;
        if(bool(a.count&1)!=(tr<0))a.count++;
        std::string answer=std::to_string(a.count)+" "+margin.str()+" "+a.r.str();
        if(answer.size()>=size_t(maxlen))return 3;
        std::memcpy(out,answer.c_str(),answer.size()+1);
        return 0;
    }catch(...){return 4;}
}
