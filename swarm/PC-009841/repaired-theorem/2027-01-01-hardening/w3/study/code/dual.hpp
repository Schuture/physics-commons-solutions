// Automatic differentiation of the analytic extension on the corner.
// Components are the value, its derivative in K at fixed a,v,
// and its derivative in v at fixed a,K.
#pragma once
#include "models.hpp"
namespace w3 {
struct Dual {
    Model f,k,v;
    Dual(){}
    Dual(long a):f(a){}
    explicit Dual(const Ball& a):f(a){}
    explicit Dual(const Model& a):f(a){}
    Dual(const Model&a,const Model&b,const Model&c):f(a),k(b),v(c){}
    Ball range()const{return f.range();}
    double mid()const{return f.mid();}
    void add(const Dual& a){f.add(a.f);k.add(a.k);v.add(a.v);}
    Dual average()const{return {f.average(),k.average(),v.average()};}
    void inflate(const Up&r){f.inflate(r);k.inflate(r);v.inflate(r);}
};
inline Dual operator+(const Dual&a,const Dual&b){return {a.f+b.f,a.k+b.k,a.v+b.v};}
inline Dual operator-(const Dual&a,const Dual&b){return {a.f-b.f,a.k-b.k,a.v-b.v};}
inline Dual operator-(const Dual&a){return {-a.f,-a.k,-a.v};}
inline Dual operator*(const Dual&a,const Dual&b){
    return {a.f*b.f,a.f*b.k+a.k*b.f,a.f*b.v+a.v*b.f};
}
inline Dual operator*(long a,const Dual&b){return {a*b.f,a*b.k,a*b.v};}
inline Dual operator*(const Dual&a,long b){return b*a;}
inline Dual operator/(const Dual&a,long b){return {a.f/b,a.k/b,a.v/b};}
inline Dual chain(const Dual& a,const Model& b,const Model& d){return {b,d*a.k,d*a.v};}
inline Dual inv(const Dual&a){Model b=inv(a.f);return chain(a,b,-sq(b));}
inline Dual operator/(const Dual&a,const Dual&b){return a*inv(b);}
inline Dual operator/(long a,const Dual&b){return a*inv(b);}
inline Dual sq(const Dual&a){return chain(a,sq(a.f),2*a.f);}
inline Dual expm(const Dual&a){Model b=expm(a.f);return chain(a,b,b);}
inline Dual root(const Dual&a){
    Model b=root(a.f);return chain(a,b,inv(2*b));
}
inline Dual logL(const Dual&a,int i){
    need(i==1,"only L1 differentiated");
    return chain(a,logL(a.f,1),inv(1-a.f)-logL(a.f,2));
}
inline Dual phi(const Dual&a,int i){
    Model b=phi(a.f,i);
    return chain(a,b,b-i*phi(a.f,i+1));
}
inline Dual scale(const Dual&a,const Ball& b){
    return {scale(a.f,b),scale(a.k,b),scale(a.v,b)};
}
} // namespace w3
