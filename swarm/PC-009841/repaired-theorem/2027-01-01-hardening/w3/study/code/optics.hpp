// Real-valued formulas, instantiated over Taylor models or pairs of
// derivatives. Labels in comments refer to the replacement appendix.
#pragma once
#include "dual.hpp"
#include <type_traits>
#include <vector>
namespace w3 {
template<class A> constexpr bool corner=std::is_same<A,Dual>::value;
struct Box {
    int group;
    double lo[3],hi[3];
    double width(int i)const{return hi[i]-lo[i];}
    double mid(int i)const{return (lo[i]+hi[i])/2;}
    Box child(int i,int side)const{
        double m=mid(i);
        need(lo[i]<m && m<hi[i],"bisection precision");
        Box x=*this; (side?x.lo[i]:x.hi[i])=m;
        return x;
    }
    Model coordinate(int i)const{return Model::variable(i,lo[i],hi[i]);}
};
struct Counter {
    long long panels=0, prelim=0, kept=0;
};
template<typename A> struct Panel {
    A T,E,m,zeta,weight;
};
template<typename A> struct Chart {
    bool second;
    A chi,H,K,q,a,t,e,p,s,v,M,M2;
    std::vector<Panel<A>> grid;
    Chart(const Box& x){
        second=x.group==1 || x.group==2;
        chi=A(x.coordinate(0));
        H=second?A(x.coordinate(1)):A(1);
        K=second?A(1):A(x.coordinate(1));
        if constexpr(corner<A>){need(!second,"derivative chart");K.k=1;}
        q=second?chi:chi*K;
        a=second?chi*H:chi;
        t=1-a; e=1-q; p=1-t*e;
    }
    void spin(const Box& x){
        if constexpr(corner<A>){v=A(x.coordinate(2));v.v=1;}
        else {s=A(x.coordinate(2));v=1-sq(s);}
    }
    // Average the entire weighted row, with the full panel length here.
    // Box-dependent choices of panel widths have no mathematical role.
    void integrate(double factor,Counter& stat){
        const double stop=corner<A>?224:160;
        double start=0;
        const double ratio=second?H.mid():1;
        grid.clear();M=A();M2=A();
        while(start<stop){
            double step=factor*std::min((second?0.16:0.12)*(start+ratio),0.065+0.037*start)
                        *(1.0+0.01*start*start);
            step=std::min(step,1.75+0.04*start);
            double end=std::min(stop,start+step);
            need(start<end && end<=stop && grid.size()<8000,"partition");
            A Y(Model::variable(3,start,end));
            Ball len=Ball::dy(end)-Ball::dy(start);
            A weight=scale(expm(-Y),len);
            Panel<A> cell;
            cell.weight=weight;
            cell.T=q*Y;
            cell.E=expm(-cell.T);
            A KY=second?Y:K*Y;
            A di,alt;
            bool useAlt=false;
            if(cell.T.range()>Ball::dy(0.375) && (1-t*cell.E).range().positive()){
                di=chi/(1-t*cell.E);
            }else{
                A ph=t*phi(-cell.T,1);
                A den=H+KY*ph;
                if constexpr(!corner<A>){
                    if(second && start>ratio && cell.T.mid()<0.5 && ph.range()>half()){
                        alt=inv(ph);useAlt=true;
                    }
                }
                if constexpr(corner<A>) di=inv(den);
                else{
                    Ball hmin=maxpoint(H.range().lower(),0);
                    Ball tmin=maxpoint(t.range().lower(),0);
                    Ball kmin=maxpoint(K.range().lower(),0);
                    Ball floor=(hmin+tmin*kmin*Ball::dy(start)/(1+cell.T.range().upper())).lower();
                    if(den.range()>floor/2)di=inv(den);
                    else{
                        // T/(1+T) <= 1-exp(-T). All the factors
                        // in H + t K Y / (1+T) are nonnegative.
                        need(floor.positive(),"di bound");
                        // This cap varies on the integration segment. Enclose
                        // every value in a fixed center plus a POINTWISE
                        // error, never an arbitrary polynomial coefficient.
                        Ball radius=shift((1/floor).upper(),-1);
                        di=A(radius);
                        di.inflate(radius.mag());
                    }
                }
            }
            cell.m=second?H*di:di;
            cell.zeta=useAlt?(1-cell.m)*alt:KY*di;
            A row=second?weight*cell.zeta:weight*Y*di;
            M.add(row.average());
            M2.add((row*cell.E).average());
            grid.push_back(std::move(cell));
            start=end;
            ++stat.prelim;
        }
        need(start==stop,"partition end");
        M.inflate(Ball::pow2(-150).mag());M2.inflate(Ball::pow2(-150).mag());
    }
};
template<class A> void tailguard(const A& x,long lim){
    need(smaller(x.range(),lim),"tail guard");
    if constexpr(corner<A>){
        need(smaller(x.k.range(),100)&&smaller(x.v.range(),100),"derivative tail guard");
    }
}
template<typename A> struct Optical {
    const Chart<A>& d;
    A Z,z,X,B,F,ib,P0,P,H0,W,w,R,D,cp,cm,Gt,Gm,g,Ep,U1,Yc,N,J,j,
        tj,t1,Zh,Xj,av,DU;
    bool regular=true,fullU=true;
    explicit Optical(const Chart<A>& c):d(c) {
        const auto &M=c.M,&H=c.H,&K=c.K,&a=c.a,&t=c.t,&e=c.e,&v=c.v;
        // w3:scalars
        Z=K*M; z=t*e*Z; X=1-z; B=1-a*z; F=1-(1+a)*z/2;
        ib=inv(B);
        H0=M*(H+t*K)/(1+H*t*sq(e)*M);
        P0=X*ib; P=a*P0; W=2*H0*F*sq(ib);
        R=W/2-Z*ib;
        A te=t*e, tte=t*te, gap=tte*W;
        w=1-gap;
        // w3:roots
        A pv=P*v; D=1-sq(pv);av=a*v;
        A sum=root(1+v)+root(1+w*v);
        A coef=e*sq(W)/2;
        A cpbar=coef/sq(sum);
        cp=sq(t)*cpbar;
        A cmbar;
        if constexpr(corner<A>){
            cmbar=coef/sq(root(1-v)+root(1-w*v));cm=sq(t)*cmbar;
        }else{
            A wm=sq(c.s)+gap*v;
            regular=wm.range().positive();
            if(regular){
                A den=sq(c.s+root(wm));
                regular=den.range().positive();
                if(regular){cmbar=coef/den;cm=sq(t)*cmbar;}
            }
            if(!regular){
                // Physical c_- lies in [0,W/2], also when s=0.
                Ball cap=(W.range()/2).upper();
                need(cap.nonnegative(),"root fallback");
                // This bound concerns parameters only. Use a
                // pointwise error here too, keeping the center narrow.
                Ball radius=shift(cap,-1);
                cm=Model(radius);cm.inflate(radius.mag());
            }
        }
        A rp=R+v*cp,rm=R-v*cm;
        Gt=ib-te*(W/2+v*cp);Gm=ib-te*(W/2-v*cm);
        g=Gt/(1+pv);Ep=Gt/(1+av*te*rp);
        need((av*g).range()<Ball::dy(0.75),"tilt margin");
        // w3:geom
        A C0=((1-pv)*cp+(1+pv)*cm)/2;
        A corr=a*e*rp*rm;
        U1=cp+cm-t*corr;
        A scale0=av*te*v;
        N=1+scale0*U1; Yc=1+scale0*(C0-P*R);
        A iy=inv(Yc);
        j=N*iy; J=(C0-P*R-U1)*iy;
        need(j.range()>half() && j.range()<3,"harmonic mean");
        // DU is D U1/t in the first log prefactor only.
        if constexpr(corner<A>) DU=D*(t*(cpbar+cmbar)-corr);
        else if(t.range()>Ball::dy(0.0625))DU=D*U1/t;
        else if(regular && (t*(cpbar+cmbar)).range().lower()>-1)
            DU=D*(t*(cpbar+cmbar)-corr);
        else {DU=-D*corr;fullU=false;}
        // w3:rowdefs
        A Ld=((1-pv)*Gt+(1+pv)*Gm)/2;
        tj=2*D*e*J; t1=2*sq(Ld)*iy-Gt*Gm;
        Xj=D*(1+j)*te*v*J; Zh=v*(a*sq(P0)+te*U1)-N*g;
        if constexpr(corner<A>){
            for(auto ptr:{&tj,&t1,&j,&J,&Ep,&g,&Gt,&Gm,&N,&Zh,&Xj}) tailguard(*ptr,10);
        }else{
            for(auto ptr:{&j,&Ep,&g,&N})tailguard(*ptr,3);
            tailguard(J,4);tailguard(t1,30);tailguard(Zh,8);tailguard(Xj,12);
        }
    }
    A H1()const {
        if(d.t.mid()>0.5) return (H0-1)/d.t;
        return (d.M2-(d.e+d.a*sq(d.e))*d.M)/(d.chi*(1+d.H*d.t*sq(d.e)*d.M));
    }
    A head()const{
        return DU*logL(1-N,1);
    }
    A smallCommon()const{
        return X*sq(ib)*(-1+z/2+F*(d.t*d.e*W-H1()*w));
    }
    // Jensen bound, eq:certtangent
    A jensen()const{
        const auto &H=d.H,&t=d.t,&K=d.K,&v=d.v,&e=d.e;
        A B0=H*X+t*(H+t*K),lp=(H+t*K)/B0,k=H*X/B0;
        A La=k*ib, Cc=(1-z/2+F*H1()-k*t*e)*sq(ib);
        A c1=ib+lp-t*e*W,c2=k*ib+lp-t*e*W;
        if constexpr(corner<A>){
            need(c1.range().positive()&&(c1/8+c2*v).range().positive(),"Jensen endpoints");
            return D*X*(Cc/2-7*La*v*c1/(48*sq(sq(1+v/2))));
        }else{
            Ball low=minpoint(c1.range().lower(),(c1+c2*v).range().lower());
            need(low.positive(),"Jensen lower bound");
            A den=(1+v/2)*(1+w*v/2)*(1+P*v/2)*(1+k*v/2);
            return D*X*(Cc/2-scale(La*v,low)/(6*den));
        }
    }
    // eq:row, eq:certscaled. All multipliers outside the row are in
    // one place to avoid ambiguity about the number of m_0 factors.
    A measure(bool scaled,bool loss,Counter& stat)const{
        const auto &t=d.t,&e=d.e,&v=d.v;
        A TevJ=e*v*J, jEp=j*Ep, mjD=-2*t*j*D, gg=2*g;
        A avt=av*t, base=2*Xj+Zh;
        A vd;
        if constexpr(!corner<A>){if(loss)vd=v/D;}
        A result;
        for(auto& y:d.grid){
            ++stat.panels;
            const auto &E=y.E,&m=y.m,&T=y.T,&zeta=y.zeta;
            A R0=t*E, mv=m*v, b=R0*mv*Ep;
            A Ze=zeta*E;
            A Lb=T*TevJ+jEp*Ze*(2-b);
            A Kb=gg*(T+t*Ze*(2-b));
            A rz=R0*Zh;
            A V=base+rz+Ep*R0*(D-mv*(Xj+rz));
            A A1=E*(t1+2*zeta*Ep*V+N*sq(Kb)*phi(av*Kb,2))
                   +mjD*sq(Lb)*phi(avt*Lb,2);
            A full=tj*(1-j*zeta)+m*A1;
            A row=scaled?tj+A1:full;
            if constexpr(!corner<A>){
                if(loss && T.mid()<32){
                    A C=vd*full-2*Ze*Ep;
                    A fac=t*R0;
                    A b0=fac*mv*C;
                    if(b0.range()>Ball::dy(-0.875)){
                        A term=D*fac*sq(C)*logL(-b0,2);
                        if(!scaled)term=m*term;
                        A integrated=(y.weight*term).average();
                        if(integrated.range().positive()||
                           integrated.err.estimate()<0.25*std::abs(integrated.mid())){
                            row=row-term; ++stat.kept;
                        }
                    }
                }
            }
            if(scaled)row=m*row;
            result.add((y.weight*row).average());
        }
        if(scaled)result.inflate((d.H.range()*Ball::pow2(-45)).mag());
        else result.inflate(Ball::pow2(-45).mag());
        return result;
    }
};
} // namespace w3
