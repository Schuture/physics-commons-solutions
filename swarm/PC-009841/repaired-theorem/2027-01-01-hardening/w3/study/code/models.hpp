// Four-variable Taylor models over Arb. Slots 0..3 are linear,
// 4..7 are squares, 8..13 are cross products. Variable 3 is Y.
#pragma once
#ifdef W3_MPFR
#include "mpfr_intervals.hpp"
#else
#include "balls.hpp"
#endif

namespace w3 {
struct Model {
    Ball c, p[14];
    Up err;
    Model(){}
    Model(long s):c(s){}
    explicit Model(const Ball& s):c(s){}
    static Model variable(int i,double lo,double hi){
        Ball a=Ball::dy(lo), b=Ball::dy(hi);
        need(a<b,"empty segment");
        Model x(shift(a+b,-1));x.p[i]=shift(b-a,-1);return x;
    }
    Up lin()const{
        Up l;for(int i=0;i<4;i++)l.add(p[i].mag());return l;
    }
    Up quad()const{
        Up q;for(int i=4;i<14;i++)q.add(p[i].mag());return q;
    }
    // Tighter range via x_i^2 in [0,1].
    Ball range()const{
        Ball b=c;Up r=err+lin();
        for(int i=4;i<8;i++){
            Ball d=shift(p[i],-1);
            b.add(d);r.add(d.mag());
        }
        for(int i=8;i<14;i++)r.add(p[i].mag());
        b.widen(r); return b;
    }
    void add(const Model& x){
        c.add(x.c); for(int i=0;i<14;i++)p[i].add(x.p[i]);err.add(x.err);
    }
    void inflate(const Up& r){err.add(r);}
    Model average()const{
        Model m(c+p[7]*third());
        for(int i:{0,1,2,4,5,6,8,9,11})m.p[i]=p[i];
        m.err=err;
        return m;
    }
    double mid()const{return c.estimate();}
};
inline Model operator+(const Model&a,const Model&b){
    Model m(a.c+b.c);for(int i=0;i<14;i++)m.p[i]=a.p[i]+b.p[i];
    m.err=a.err+b.err;return m;
}
inline Model operator-(const Model&a,const Model&b){
    Model m(a.c-b.c);for(int i=0;i<14;i++)m.p[i]=a.p[i]-b.p[i];
    m.err=a.err+b.err;return m;
}
inline Model operator-(const Model&a){
    Model m(-a.c);for(int i=0;i<14;i++)m.p[i]=-a.p[i];
    m.err=a.err;return m;
}
inline Model operator+(const Model&a,long b){Model m=a;m.c.add(b);return m;}
inline Model operator+(long a,const Model&b){return b+a;}
inline Model operator-(const Model&a,long b){return a+(-b);}
inline Model operator-(long a,const Model&b){return (-b)+a;}
inline Model scale(const Model&a,const Ball&b){
    Model m(a.c*b);for(int i=0;i<14;i++)m.p[i]=a.p[i]*b;
    m.err=a.err*b.mag();return m;
}
inline Model operator*(const Model&a,long n){return scale(a,n);}
inline Model operator*(long n,const Model&a){return scale(a,n);}
inline Model operator/(const Model&a,long n){return scale(a,Ball(1)/n);}
inline Model operator*(const Model&a,const Model&b){
    Model m(a.c*b.c);
    for(int i=0;i<14;i++){
        m.p[i]=a.p[i]*b.c;
        m.p[i].addmul(a.c,b.p[i]);
    }
    int k=8;
    for(int i=0;i<4;i++){
        m.p[4+i].addmul(a.p[i],b.p[i]);
        for(int j=i+1;j<4;j++){
            m.p[k].addmul(a.p[i],b.p[j]);
            m.p[k++].addmul(a.p[j],b.p[i]);
        }
    }
    Up l=a.lin(),s=b.lin(),q=a.quad(),h=b.quad();
    // The two omitted chunks of the polynomial product are
    // (Q_a+err_a)(L_b+Q_b+err_b) and L_a(Q_b+err_b).
    m.err=(q+a.err)*(s+h+b.err)+l*(h+b.err)+a.c.mag()*b.err+b.c.mag()*a.err;
    return m;
}
inline Model sq(const Model&a){
    Model m(a.c*a.c);
    Ball t=shift(a.c,1);
    for(int i=0;i<14;i++)m.p[i]=t*a.p[i];
    int k=8;
    for(int i=0;i<4;i++){
        m.p[4+i].addmul(a.p[i],a.p[i]);
        Ball b=shift(a.p[i],1);
        for(int j=i+1;j<4;j++)m.p[k++].addmul(b,a.p[j]);
    }
    Up l=a.lin(),h=a.quad()+a.err;
    m.err=t.mag()*a.err+h*(h+l+l);
    return m;
}
inline Model compose(const Model&x,const Ball&v,const Ball&d,const Ball&d2,const Up&r3){
    Model m(v);
    for(int i=0;i<14;i++)m.p[i]=d*x.p[i];
    int k=8;
    for(int i=0;i<4;i++){
        Ball b=d2*x.p[i];
        m.p[4+i].addmul(b,x.p[i]);b=shift(b,1);
        for(int j=i+1;j<4;j++)m.p[k++].addmul(b,x.p[j]);
    }
    Up l=x.lin(),h=x.quad()+x.err,t=l+h;
    m.err=d.mag()*x.err+d2.mag()*h*(t+l)+r3*t*t*t;
    return m;
}
inline Model inv(const Model& x){
    Ball lo=x.range().lower();
    need(lo.positive() && x.c.positive(),"positive reciprocal");
    Ball b=1/x.c, b2=b*b, b3=b2*b;
    return compose(x,b,-b2,b3,(b3/lo).mag());
}
inline Model operator/(const Model& a,const Model& b){return a*inv(b);}
inline Model operator/(long a,const Model& b){return inv(b)*a;}
inline Model root(const Model& x){
    need(x.range().positive() && x.c.positive(),"positive square root");
    Ball b=b_sqrt(x.c),d=half()/b,d2=-d/(4*x.c);
    return compose(x,b,d,d2,(3*d2/x.c).mag());
}
inline Model expm(const Model&x){
    Ball b=b_exp(x.c);Up r=b_exp(x.range().upper()).mag()/6;
    return compose(x,b,b,shift(b,-1),r);
}
enum class Kind{phi,logseries};
// Enclose coefficients of degrees 0,1,2 at any point of the center ball.
struct Coeff {Ball v,d,s;};
inline Coeff series(const Ball&b,Kind kind,int i){
    need(1<=i && i<=3,"series index");
    Coeff j;
    if(b.mag().at_most_eighth()){
        // |b| <= 1/8. Log series through 20 or phi through 12.
        static const auto coeff=[](){
            std::array<std::array<Ball,21>,6> t;
            for(int h=1;h<=3;h++){
                Ball f=1;
                for(int n=1;n<=h;n++) f=f/n;
                for(int n=0;n<=20;n++){
                    t[h-1][n]=f;t[h+2][n]=Ball(1)/(n+h);
                    f=f/(n+h+1);
                }
            }
            return t;
        }();
        bool log=kind==Kind::logseries;
        const auto& a=coeff[log?i+2:i-1];
        int n=log?20:12;
        j.v=a[n];
        for(int k=n-1;k>=0;k--){
            Ball p=j.d;p.addmul(b,j.s);
            Ball q=j.v;q.addmul(b,j.d);
            Ball old=j.v;j.s=p;j.d=q;
            j.v=a[k];j.v.addmul(b,old);
        }
        j.v.widen2(-50);j.d.widen2(-50);j.s.widen2(-50);
        return j;
    }
    Ball rec=1/b;
    if(kind==Kind::phi){
        j.v=j.d=b_exp(b);j.s=shift(j.v,-1);
        Ball constant=1;
        for(int k=1;k<=i;k++){
            j.v=(j.v-constant)*rec;j.d=(j.d-j.v)*rec;j.s=(j.s-j.d)*rec;
            constant=constant/k;
        }
    }else{
        j.v=-b_log1p(-b);j.d=1/(1-b);j.s=shift(sq(j.d),-1);
        for(int k=1;k<=i;k++){
            if(k>1)j.v=j.v-Ball(1)/(k-1);
            j.v=j.v*rec;j.d=(j.d-j.v)*rec;j.s=(j.s-j.d)*rec;
        }
    }
    return j;
}
inline Ball Lval(const Ball&x,int i){return series(x,Kind::logseries,i).v;}
inline Model logL(const Model&x,int i){
    Ball hi=x.range().upper();need(hi<1 && x.c<1,"log series");
    Coeff j=series(x.c,Kind::logseries,i);
    return compose(x,j.v,j.d,j.s,(j.s/(1-hi)).mag());
}
inline Model phi(const Model&x,int i){
    Coeff j=series(x.c,Kind::phi,i);
    Ball hi=x.range().upper();
    Ball b=hi.positive()?b_exp(hi):Ball(1);
    Up r=b.mag()/(i==1?24:120);
    return compose(x,j.v,j.d,j.s,r);
}
} // namespace w3
