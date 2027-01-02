// Optional second arithmetic backend. The primary proof uses FLINT Arb.
// This cross-check uses MPFR endpoints and MPFR upper remainders only.
#pragma once
#include <mpfr.h>
#include <array>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <string>
#include <cstdio>
#include <cstdlib>

namespace w3 {
constexpr mpfr_prec_t prec=160;
constexpr auto down=MPFR_RNDD, up=MPFR_RNDU, near=MPFR_RNDN;
struct Refine {const char *why;};
inline void need(bool ok,const char*s){if(!ok)throw Refine{s};}
inline void check_status(){
    if(mpfr_flags_test(MPFR_FLAGS_UNDERFLOW|MPFR_FLAGS_OVERFLOW|MPFR_FLAGS_NAN|
                       MPFR_FLAGS_DIVBY0|MPFR_FLAGS_ERANGE)){
        std::fprintf(stderr,"Unexpected MPFR status, aborting\n");
        std::abort();
    }
}
inline std::string backend(){
    if(!mpfr_buildopt_tls_p())throw std::runtime_error("MPFR needs TLS");
    return std::string("MPFR ")+mpfr_get_version();
}

// Fixed-precision MPFR numbers using the public custom interface.
// The limb storage belongs to this object. Do not clear or resize.
struct Real {
    mp_limb_t data[(prec+GMP_NUMB_BITS-1)/GMP_NUMB_BITS];
    mpfr_t x;
    Real(){
        mpfr_custom_init(data,prec);
        mpfr_custom_init_set(x,MPFR_ZERO_KIND,0,prec,data);
    }
    Real(const Real& a):Real(){mpfr_set(x,a.x,near);}
    Real& operator=(const Real& a){mpfr_set(x,a.x,near);return *this;}
    int sign()const{return mpfr_sgn(x);}
    bool finite()const{return mpfr_number_p(x);}
    double estimate()const{return mpfr_get_d(x,near);}
};
struct Up:Real{
    void add(const Up& b){mpfr_add(x,x,b.x,up);}
    bool at_most_eighth()const{return mpfr_cmp_ui_2exp(x,1,-3)<=0;}
};
inline Up operator+(const Up&a,const Up&b){Up c;mpfr_add(c.x,a.x,b.x,up);return c;}
inline Up operator*(const Up&a,const Up&b){Up c;mpfr_mul(c.x,a.x,b.x,up);return c;}
inline Up operator/(const Up&a,unsigned long k){Up c;mpfr_div_ui(c.x,a.x,k,up);return c;}

struct Ball {
    Real l,h;
    Ball(){}
    Ball(long i){mpfr_set_si(l.x,i,near);h=l;}
    explicit Ball(const Real&r):l(r),h(r){}
    static Ball dy(double v){
        need(std::isfinite(v),"dyadic");
        Real r;mpfr_set_d(r.x,v,near);return Ball(r);
    }
    static Ball pow2(int n){Real r;mpfr_set_ui_2exp(r.x,1,n,near);return Ball(r);}
    bool positive()const{return l.sign()>0;}
    bool negative()const{return h.sign()<0;}
    bool nonnegative()const{return l.sign()>=0;}
    bool finite()const{check_status();return l.finite()&&h.finite()&&mpfr_lessequal_p(l.x,h.x);}
    bool exact()const{return mpfr_equal_p(l.x,h.x);}
    bool zero()const{return exact() && l.sign()==0;}
    Up mag()const{
        Up r;mpfr_abs(r.x,mpfr_cmpabs(l.x,h.x)>0?l.x:h.x,up);return r;
    }
    Ball upper()const{need(finite(),"upper");return Ball(h);}
    Ball lower()const{need(finite(),"lower");return Ball(l);}
    void add(const Ball&b){mpfr_add(l.x,l.x,b.l.x,down);mpfr_add(h.x,h.x,b.h.x,up);}
    void addmul(const Ball&a,const Ball&b);
    void widen(const Up&d){mpfr_sub(l.x,l.x,d.x,down);mpfr_add(h.x,h.x,d.x,up);}
    void widen2(int n){widen(pow2(n).mag());}
    double estimate()const{
        Real r;mpfr_add(r.x,l.x,h.x,near);mpfr_div_2ui(r.x,r.x,1,near);
        return r.estimate();
    }
    double updouble()const{check_status();return mpfr_get_d(h.x,up);}
};
inline Ball operator+(const Ball&a,const Ball&b){
    Ball c;mpfr_add(c.l.x,a.l.x,b.l.x,down);mpfr_add(c.h.x,a.h.x,b.h.x,up);return c;
}
inline Ball operator-(const Ball&a,const Ball&b){
    Ball c;mpfr_sub(c.l.x,a.l.x,b.h.x,down);mpfr_sub(c.h.x,a.h.x,b.l.x,up);return c;
}
inline Ball operator-(const Ball&a){
    Ball c;mpfr_neg(c.l.x,a.h.x,down);mpfr_neg(c.h.x,a.l.x,up);return c;
}
inline Ball operator*(const Ball&a,const Ball&b){
    Ball c;
    // First handle same-sign intervals via monotonicity.
    if(a.nonnegative()&&b.nonnegative()){
        mpfr_mul(c.l.x,a.l.x,b.l.x,down);mpfr_mul(c.h.x,a.h.x,b.h.x,up);
    }else if(a.h.sign()<=0&&b.h.sign()<=0){
        mpfr_mul(c.l.x,a.h.x,b.h.x,down);mpfr_mul(c.h.x,a.l.x,b.l.x,up);
    }else if(a.nonnegative()&&b.h.sign()<=0){
        mpfr_mul(c.l.x,a.h.x,b.l.x,down);mpfr_mul(c.h.x,a.l.x,b.h.x,up);
    }else if(a.h.sign()<=0&&b.nonnegative()){
        mpfr_mul(c.l.x,a.l.x,b.h.x,down);mpfr_mul(c.h.x,a.h.x,b.l.x,up);
    }else{
        Real tmp;
        mpfr_mul(c.l.x,a.l.x,b.l.x,down);mpfr_mul(c.h.x,a.l.x,b.l.x,up);
        for(auto x:{&a.l,&a.h})for(auto y:{&b.l,&b.h}){
            mpfr_mul(tmp.x,x->x,y->x,down);mpfr_min(c.l.x,c.l.x,tmp.x,down);
            mpfr_mul(tmp.x,x->x,y->x,up);mpfr_max(c.h.x,c.h.x,tmp.x,up);
        }
    }
    return c;
}
inline void Ball::addmul(const Ball&a,const Ball&b){add(a*b);}
inline Ball operator/(const Ball&a,const Ball&b){
    need(b.positive()||b.negative(),"interval division");
    Ball r;mpfr_ui_div(r.l.x,1,b.h.x,down);mpfr_ui_div(r.h.x,1,b.l.x,up);
    return a*r;
}
inline Ball shift(const Ball&a,long n){
    Ball c;mpfr_mul_2si(c.l.x,a.l.x,n,down);mpfr_mul_2si(c.h.x,a.h.x,n,up);return c;
}
inline bool operator<(const Ball&a,const Ball&b){return mpfr_less_p(a.h.x,b.l.x);}
inline bool operator<=(const Ball&a,const Ball&b){return mpfr_lessequal_p(a.h.x,b.l.x);}
inline bool operator>(const Ball&a,const Ball&b){return b<a;}
inline bool smaller(const Ball&a,long b){return a<b && a>(-b);}
inline Ball b_exp(const Ball&a){
    need(smaller(a,4096),"exponential guard");Ball c;
    mpfr_exp(c.l.x,a.l.x,down);mpfr_exp(c.h.x,a.h.x,up);return c;
}
inline Ball b_log1p(const Ball&a){
    need(a>(-1),"log1p");Ball c;
    mpfr_log1p(c.l.x,a.l.x,down);mpfr_log1p(c.h.x,a.h.x,up);return c;
}
inline Ball b_sqrt(const Ball&a){
    need(a.nonnegative(),"sqrt");Ball c;
    mpfr_sqrt(c.l.x,a.l.x,down);mpfr_sqrt(c.h.x,a.h.x,up);return c;
}
inline Ball hull(const Ball&a,const Ball&b){
    Ball c;mpfr_min(c.l.x,a.l.x,b.l.x,down);mpfr_max(c.h.x,a.h.x,b.h.x,up);return c;
}
inline Ball minpoint(const Ball&a,const Ball&b){return a<b?a:b;}
inline Ball maxpoint(const Ball&a,const Ball&b){return a>b?a:b;}
inline Ball third(){static const Ball t=Ball(1)/3;return t;}
inline Ball half(){return Ball::pow2(-1);}
inline Ball sq(const Ball&x){return x*x;}
} // namespace w3
