#pragma once
#include "optics.hpp"
namespace w3 {
// Decreasing Lc(b)=(1-b)L1(b), increasing Ld(b)=L1(b)-L2(b).
// At the upper endpoint b=1 use the limiting values.
inline Ball lcpoint(const Ball& b){return b<1?(1-b)*Lval(b,1):Ball(0);}
inline Ball ldpoint(const Ball& b){return b<1?Lval(b,1)-Lval(b,2):Ball(1);}
inline Model lc(const Model& b){
    if(b.range()<Ball::dy(0.875))return (1-b)*logL(b,1);
    Ball lo=maxpoint(0,b.range().lower()),hi=minpoint(1,b.range().upper());
    need(lo<=hi,"lc interval");
    return Model(hull(lcpoint(lo),lcpoint(hi)));
}
// eq:smallt, using w3:diff
inline Model dd(const Optical<Model>&o){
    const auto &c=o.d;
    Model b=sq(o.P*c.v),r0=(o.w+o.P)*(o.ib-c.t*c.e*o.W);
    Model h;
    if(b.range()<Ball::dy(0.8))h=logL(b,1)-logL(b,2);
    else{
        Ball lo=maxpoint(0,b.range().lower());need(lo<1,"dd base");
        h=Model(ldpoint(lo).lower());
    }
    Model f=1;
    if(o.D.range().positive()){
        Model r=c.t*r0*sq(c.v)/o.D;
        if(r.range()<Ball::dy(0.875))f=logL(r,1);
        else{
            Ball rl=maxpoint(0,r.range().lower());need(rl<1,"dd ratio");
            f=Model(Lval(rl,1).lower());
        }
    }
    return -o.X*o.W*o.w*r0*sq(c.v)*h*f/2;
}
inline Model hf(const Model& b){return logL(-b,1)-logL(-b,2);}
inline Model tangent(const Optical<Model>&o){
    const auto&c=o.d;
    Model k=c.H*o.X/(c.H*o.X+c.t*(c.H+c.t*c.K));
    return o.D*o.X*(o.P*hf(o.P*c.v)-k*hf(k*c.v)+(hf(c.v)-o.w*hf(o.w*c.v))/2)
           /(sq(c.t)*c.t*c.e);
}
struct Bound {
    Ball upper,other;
    std::string mode;
    Model total;
    bool ok()const{return upper.finite() && upper.negative() &&
                         other.finite() && other.negative();}
};
inline Bound ordinary(const Optical<Model>&o,Counter&stat){
    const auto& c=o.d;
    Model base, extraJ, extraT;
    bool scaled=false;
    Model head=o.head();
    Model dc=lc(sq(o.P*c.v));
    std::string mode;
    if(c.second && c.H.mid()<0.04 && c.q.mid()<0.34 && o.J.range().negative()
       && c.t.range().positive()){
        Model Cq=-(c.H+c.t)*head+c.H*sq(o.P0)*dc/c.t
                    -o.tj*(Model(1)/2+c.q/6+2*c.H*(1-o.J));
        if(Cq.range().negative()){
            Ball qlo=maxpoint(0,c.q.range().lower());
            base=Model((qlo*Cq.range().upper()).upper());
            scaled=true;
            mode="S";
        }
    }
    if(!scaled){
        base=-c.p*head;
        if(c.t.range()>Ball::dy(0.0625)){
            mode="F";
            Model aw=sq(o.w*c.v),last;
            if(aw.range()<Ball::dy(0.875)) last=logL(aw,1);
            else {
                Ball lo=maxpoint(0,aw.range().lower());
                need(lo<1,"aw");
                last=Model(Lval(lo,1).lower());
            }
            base.add((c.a*sq(o.P0)*dc-o.D*o.X*o.W*o.w*last/2)/c.t);
        }else{
            mode="D";
            base.add(o.smallCommon()*dc);
            base.add(dd(o));
        }
    }
    if(!o.regular)mode+="R";
    if(!o.fullU)mode+="U";
    bool loss=o.D.range().positive() && (scaled || c.a.mid()<0.6);
    Model val=base+o.measure(scaled,loss,stat);
    Ball top=val.range().upper();
    std::string tail;
    Model best=val;
    if(!top.negative()){
        auto tryextra=[&](auto function,const char *kind){
            try{
                Model cand=val+function();
                Ball res=cand.range().upper();
                if(res<top){top=res;tail=kind;best=cand;}
            }catch(const Refine&){} // optional second bound unavailable
        };
        if(c.t.range()>Ball::dy(0.625) && c.e.range()>Ball::dy(0.5))
            tryextra([&](){return tangent(o);},"T");
        if(!top.negative())tryextra([&](){return o.jensen();},"J");
    }
    return {top,top,mode+tail,best};
}
inline Bound critical(const Optical<Dual>&o,Counter&stat){
    const auto& c=o.d;
    Dual val=-c.p*o.head()+o.smallCommon()*o.D*logL(sq(o.P*c.v),1)
               +o.jensen()+o.measure(false,false,stat);
    return {val.k.range().upper(),val.v.range().upper(),"C",val.k};
}
} // namespace w3
