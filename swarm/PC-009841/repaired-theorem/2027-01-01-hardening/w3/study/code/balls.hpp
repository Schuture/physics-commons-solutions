// C++ wrappers for FLINT Arb. Double is used to schedule work and to
// specify dyadic endpoints. Domain checks and the sign test are in Arb.
#pragma once
#include <arb.h>
#include <array>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <string>
#include <cstdio>

namespace w3 {
constexpr slong prec = 128;
inline std::string backend(){return std::string("FLINT ")+flint_version;}
struct Refine {const char* why;};
inline void need(bool ok, const char* s){ if(!ok) throw Refine{s}; }

// Nonnegative upper bounds, handled by FLINT mag.
struct Up {
    mag_t x;
    Up(){mag_init(x);}
    Up(const Up& a){mag_init_set(x,a.x);}
    Up& operator=(const Up& a){mag_set(x,a.x);return *this;}
    ~Up(){if(COEFF_IS_MPZ(MAG_EXP(x)))mag_clear(x);}
    void add(const Up& b){mag_add(x,x,b.x);}
    bool finite()const{return mag_is_finite(x);}
    double estimate()const{return mag_get_d(x);}
    bool at_most_eighth()const{return mag_cmp_2exp_si(x,-3)<=0;}
};
inline Up operator+(const Up&a,const Up&b){Up c;mag_add(c.x,a.x,b.x);return c;}
inline Up operator*(const Up&a,const Up&b){Up c;mag_mul(c.x,a.x,b.x);return c;}
inline Up operator/(const Up&a,unsigned long n){Up c;mag_div_ui(c.x,a.x,n);return c;}

struct Ball {
    arb_t x;
    Ball(){arb_init(x);}
    Ball(long a):Ball(){arb_set_si(x,a);}
    Ball(const Ball& a):Ball(){arb_set(x,a.x);}
    Ball& operator=(const Ball& a){arb_set(x,a.x);return *this;}
    ~Ball(){
        if(ARF_HAS_PTR(arb_midref(x))||COEFF_IS_MPZ(ARF_EXP(arb_midref(x)))||
           COEFF_IS_MPZ(MAG_EXP(arb_radref(x))))arb_clear(x);
    }
    static Ball dy(double d){
        need(std::isfinite(d),"dyadic");
        Ball a;arb_set_d(a.x,d);return a;
    }
    static Ball pow2(int n){Ball a(1);arb_mul_2exp_si(a.x,a.x,n);return a;}
    bool zero()const{return arb_is_zero(x);}
    bool positive()const{return arb_is_positive(x);}
    bool negative()const{return arb_is_negative(x);}
    bool nonnegative()const{return arb_is_nonnegative(x);}
    bool finite()const{return arb_is_finite(x);}
    bool exact()const{return arb_is_exact(x);}
    Up mag()const{Up m;arb_get_mag(m.x,x);return m;}
    Ball upper()const{
        need(finite(),"nonfinite upper");
        Ball a;arb_get_ubound_arf(arb_midref(a.x),x,prec);return a;
    }
    Ball lower()const{
        need(finite(),"nonfinite lower");
        Ball a;arb_get_lbound_arf(arb_midref(a.x),x,prec);return a;
    }
    void add(const Ball& b){arb_add(x,x,b.x,prec);}
    void addmul(const Ball& a,const Ball& b){arb_addmul(x,a.x,b.x,prec);}
    void widen(const Up& u){arb_add_error_mag(x,u.x);}
    void widen2(int n){arb_add_error_2exp_si(x,n);}
    double estimate()const{return arf_get_d(arb_midref(x),ARF_RND_NEAR);}
    // Used only in logging. The return value is rounded up.
    double updouble()const{
        Ball a=upper();
        return arf_get_d(arb_midref(a.x),ARF_RND_CEIL);
    }
};
inline Ball operator+(const Ball&a,const Ball&b){Ball c;arb_add(c.x,a.x,b.x,prec);return c;}
inline Ball operator-(const Ball&a,const Ball&b){Ball c;arb_sub(c.x,a.x,b.x,prec);return c;}
inline Ball operator-(const Ball&a){Ball c;arb_neg(c.x,a.x);return c;}
inline Ball operator*(const Ball&a,const Ball&b){Ball c;arb_mul(c.x,a.x,b.x,prec);return c;}
inline Ball operator/(const Ball&a,const Ball&b){
    need(arb_is_nonzero(b.x),"ball division");
    Ball c;arb_div(c.x,a.x,b.x,prec);return c;
}
inline Ball shift(const Ball&a,slong n){Ball b;arb_mul_2exp_si(b.x,a.x,n);return b;}
inline bool operator<(const Ball&a,const Ball&b){return arb_lt(a.x,b.x);}
inline bool operator>(const Ball&a,const Ball&b){return arb_gt(a.x,b.x);}
inline bool operator<=(const Ball&a,const Ball&b){return arb_le(a.x,b.x);}
inline bool smaller(const Ball&a,long b){return a<b && a>(-b);}
inline Ball b_exp(const Ball&a){
    need(smaller(a,4096),"exponential guard");
    Ball c;arb_exp(c.x,a.x,prec);return c;
}
inline Ball b_log1p(const Ball&a){
    need(a>(-1),"log1p");Ball c;arb_log1p(c.x,a.x,prec);return c;
}
inline Ball b_sqrt(const Ball&a){
    need(a.nonnegative(),"sqrt");Ball c;arb_sqrt(c.x,a.x,prec);return c;
}
inline Ball hull(const Ball&a,const Ball&b){
    Ball c;arb_union(c.x,a.x,b.x,prec);return c;
}
inline Ball absup(const Ball& a){
    Ball c;arb_get_abs_ubound_arf(arb_midref(c.x),a.x,prec);return c;
}
inline Ball minpoint(const Ball&a,const Ball&b){return a<b?a:b;}
inline Ball maxpoint(const Ball&a,const Ball&b){return a>b?a:b;}
inline Ball third(){static const Ball t=Ball(1)/3;return t;}
inline Ball half(){return Ball::pow2(-1);}
inline Ball sq(const Ball& x){return x*x;}
} // namespace w3
