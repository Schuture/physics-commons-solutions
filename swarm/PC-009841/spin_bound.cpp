// Verification of the spin inequality in scalar.md.
// Use binary64 round-to-nearest with contraction disabled. See rounding.md.
#include <limits>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <vector>
#include <atomic>
#include <cfenv>
#include <exception>
#include <omp.h>
using namespace std;
struct Split {};
inline void check(bool b){if(!b)throw Split{};}
inline double up(double x){return x*1.0000000000001+1.e-250;}
// Taylor model in three box variables and one integration variable.
struct T {
  double c,l[4],q[10],r;
  T():T(0.){}
  T(double x): c(x),l{},q{},r(0){}
  T(double x,double err):c(x),l{},q{},r(err){}
  double d1()const{return abs(l[0])+abs(l[1])+abs(l[2])+abs(l[3]);}
  double d2()const{double z=0; for(double y:q) z+=abs(y);return z;}
  double d()const{return up(d1()+d2()+r);}
  double n()const{return up(abs(c)+d1()+d2()+r);}
  double hi()const{return c+up(d()+1.e-15*abs(c));}
  double lo()const{return c-up(d()+1.e-15*abs(c));}
  static T var(int i,double a,double b){ T t((a+b)*0.5); t.l[i]=(b-a)*0.5; t.r=1.e-15*(abs(a)+abs(b));return t;}
  static T hull(double a,double b){double n=abs(a)+abs(b);return T((a+b)*.5,up(.5*(b-a)+n*1.e-15));}
};
inline T operator-(T a){
 a.c=-a.c; for(double &l:a.l)l=-l; for(double &q:a.q)q=-q;return a;
}
inline T operator+(const T&a,const T&b){
 T s;s.c=a.c+b.c;
 for(int i=0;i<4;i++)s.l[i]=a.l[i]+b.l[i];
 for(int i=0;i<10;i++)s.q[i]=a.q[i]+b.q[i];
 s.r=up(a.r+b.r+1e-15*(a.n()+b.n()));
 return s;
}
inline T operator-(const T&a,const T&b){return a+(-b);}
inline T operator*(T a,double b){
 double r=up(abs(b)*(a.r+1.e-15*a.n()));
 a.c*=b;for(double &l:a.l)l*=b;for(double &q:a.q)q*=b;a.r=r;return a;
}
inline T operator*(double b,T a){return a*b;}

inline T operator*(const T&a,const T&b){
 T s; s.c=a.c*b.c;
 for(int i=0;i<4;i++)s.l[i]=a.c*b.l[i]+a.l[i]*b.c;
 int k=0;
 for(int i=0;i<4;i++) for(int j=i;j<4;j++,k++){
  s.q[k]=a.q[k]*b.c+b.q[k]*a.c+a.l[i]*b.l[j]+(i==j?0:a.l[j]*b.l[i]);
 }
 double f=a.d1(),g=b.d1(),h=a.d2(),j=b.d2();
 s.r=up(a.r*(abs(b.c)+g+j+b.r)+b.r*(abs(a.c)+f+h)+h*(g+j)+f*j
      + 3.e-15*(abs(a.c)+f+h)*(abs(b.c)+g+j));
 return s;
}
inline T sq(const T&a){return a*a;}
inline T unary(const T&a,double x,double y,double z,double w,double ep){
 check(a.n()<1.e28);
 T s;s.c=x;
 for(int i=0;i<4;i++)s.l[i]=y*a.l[i];
 int k=0;for(int i=0;i<4;i++) for(int j=i;j<4;j++,k++) s.q[k]=y*a.q[k]+(i==j?z:2*z)*a.l[i]*a.l[j];
 double f=a.d1(),g=a.d2()+a.r,d=f+g;
 s.r=up(ep*(1+d+d*d)+abs(y)*a.r+abs(z)*g*(2*f+g)+w*d*d*d
          +4e-15*(abs(y)+abs(z)*f)*f+5e-15*abs(y)*g);
 return s;
}
inline T inv(const T&a){
 double x=a.c, m=a.lo();
 check(m>0);
 double y=1/x;check(y<1.e26);
 return unary(a,y,-y*y,y*y*y,up(y*y*y/m),0)+T(0,up(4.e-15*y*(1+y*a.d()+(y*a.d())*(y*a.d()))));
}
inline T operator/(const T&a,const T&b){return a*inv(b);}
inline T root(const T&a){
 double x=a.c,m=a.lo();check(m>0 && x>1.e-40);
 double y=sqrt(x);double z=.5/y;
 // rationalized sqrt error <= 3*z*d^3/(4*x*x)
 return unary(a,y,z,-.25*z/x,up(.75*z/(x*x)),0)+T(0,up(4.e-15*y));
}
inline double sexp(double x){
 check(x>=-700&&x<650);
 int j=0;while(abs(x)>.125){j++;x*=.5;}
 double s=1; for(int k=14;k;k--)s=1+s*x/k;
 while(j--)s*=s;
 return s;
}
inline double sln(double x){
 check(x>1.e-100&&x<1.e100);
 int k;double z=frexp(x,&k);z=(2*z-1)/(2*z+1);
 double y=0;for(int i=37;i>=1;i-=2)y=y*z*z+1./i;
 return (k-1)*.693147180559945309417+2*z*y;
}
inline T ex(const T&a){
 double x=sexp(a.c),b=sexp(a.hi());
 return unary(a,x,x,x*.5,up(b*.1666666668),1.e-10*x);
}
// expc, -log(1-x)/x and (-x-log(1-x))/x^2
template<int i,bool logarithm> inline T special(const T&a){
 double x=a.c,b=a.hi();
 if constexpr(logarithm)check(b<1.);
 double y,z,w,ep;
 if(abs(x)<=.5){
   y=z=w=0;
   if constexpr(logarithm){
     for(int k=54;k>=0;k--){w=w*x+z;z=z*x+y;y=y*x+1./(k+i);}
   }else{
     y=1; for(int k=18;k>i;k--){w=(w*x+z)/k;z=(z*x+y)/k;y=y*x/k+1;}
     if(i==3){y/=6;z/=6;w/=6;}
     if(i==2){y*=.5;z*=.5;w*=.5;}
   }
   ep=1.e-12;
 }else{
   if constexpr(logarithm){
     y=-sln(1-x);z=1/(1-x);w=.5*z*z;
     ep=1e-12*(1+abs(y)+abs(z)+abs(w));
   }else{
     y=z=sexp(x);w=.5*y;
     ep=2.e-10*(1+abs(y))/abs(x);
   }
   for(int k=0;k<i;k++){
     if constexpr(logarithm){if(k>0)y-=1;}
     else y-=(k==2?.5:1);
     y/=x;z=(z-y)/x;w=(w-z)/x;
   }
   if constexpr(logarithm)ep*=100;
   else ep*=(i==3?500:40);
 }
 double fourth;
 if constexpr(logarithm) fourth=up((abs(w)+ep)/(1-b));
 else fourth=up(max(1.,sexp(b))*(i==1?.0416666668:.0083333335));
 return unary(a,y,z,w,fourth,ep);
}
inline T expc(T a){return special<1,false>(a);}
inline T expc2(T a){return special<2,false>(a);}
inline T L(T a){return special<1,true>(a);}
inline T Log2(T a){return special<2,true>(a);}
inline T integ(T f,double rad){
 f.r=up(f.r+2e-15*abs(f.q[9]));f.c+=f.q[9]/3.;f.l[3]=0; f.q[3]=f.q[6]=f.q[8]=f.q[9]=0;
 f.r=up(f.r+2e-15*(abs(f.c)+abs(f.q[9])));
 return f*(rad*2.);
}


struct Row{
 T Y,w,E,Z,m; // e^-T, T/I, a/I
};
// The two one-dimensional integrals that specify the input point.
struct Domain{
 T a,t,q,e,H,K,p,M,N,X,z,Z,B,W,H0,H1,P,P0,R,F,B0;
 vector<Row> rows;
 Domain(bool side,T chi,T h,int n){
  H=side?h:1; K=side?1:h;
  a=H*chi;q=K*chi;t=1-a;e=1-q;
  p=a+t*q;
  M=N=0;
  double end=160;
  for(double l=0;l<end;){
   double step=(l+max(1.e-25,H.c))*1.25/n;
   double r=min(end,l+step);
   T y=T::var(3,l,r), T0=q*y,E=ex(-T0),w=ex(-y)*T(1,1.e-15);
   T di;
   if(T0.c<.7)di=inv(H+t*K*y*expc(-T0));
   else di=chi/(1-t*E);
   T g=w*y*di;
   M=M+integ(g,(r-l)*.5);N=N+integ(g*E,(r-l)*.5);
   rows.push_back({y,w*((r-l)*.5),E,K*y*di,H*di});
   l=r;
  }
  M.r=up(M.r+1.e-30);N.r=up(N.r+1.e-30);
  Z=K*M;z=t*e*Z;X=1-z;
  T chiB=1+H*t*sq(e)*M;
  H0=M*(H+t*K)/chiB;
  H1=(t.c>.55)?(H0-1)/t:(N-(e+a*sq(e))*M)/(chi*chiB);
  B=1-a*z; F=1-(1+a)*z*.5;W=2*H0*F/sq(B);R=W*.5-Z/B;
  P0=X/B;P=a*P0;B0=H*X+t*(H+t*K);
 }
};
inline T logcval(T u){
 if(u.hi()<.995)return (1-u)*L(u);
 double l=clamp(u.lo(),0.,.99999999999999);
 return T::hull(0,(1-l)*L(T(l)).hi()+1e-12);
}
inline T logdval(T u,T r){
 T H;
 if(u.hi()<.995)H=L(u)-Log2(u);
 else {double l=clamp(u.lo(),0.,.99999999999999); H=T::hull((L(T(l))-Log2(T(l))).lo()-1.e-12,1);}
 if(r.hi()>=.98)return T(max(0.,H.lo()));
 return H*L(r);
}
struct Stats{
 T total,extra;
 int n;
};
Stats calc(const Domain& c,T y){
 auto &[a,t,q,e,H,K,p,M,N0,X,z,Z,B,W,H0,H1,P,P0,R,F,B0,rows]=c;
 T v=1-sq(y);
 T v2=sq(v);
 T w=1-sq(t)*e*W;
 T D=1-sq(P*v);
 T cp=sq(t)*e*sq(W)*.5/sq(root(1+v)+root(1+w*v)),cm;
 T wm=sq(y)+sq(t)*e*W*v;
 bool irregular=!(wm.lo()>0&&y.lo()+sqrt(wm.lo())>0);
 if(!irregular) cm=sq(t)*e*sq(W)*.5/sq(y+root(wm));
 else cm=T::hull(0,(W*.5/v).hi());
 T U1=cp+cm-a*t*e*(R+v*cp)*(R-v*cm);
 T Hp=1+a*t*e*v*(R+v*cp);

 T N=1+a*t*e*v2*U1;
 T C0=((1-P*v)*cp+(1+P*v)*cm)*.5;
 T Yc=1+a*t*e*v2*(C0-P*R);
 T j=N/Yc, J=(-P*R+C0-U1)/Yc;
 T gt=inv(B)-t*e*(W*.5+v*cp);
 T g=gt/(1+P*v);
 T mt=inv(B)-t*e*(W*.5-v*cm);
 T Ep=gt/Hp;
 T Ld=(gt*(1-P*v)+mt*(1+P*v))*.5;
 T L0=a*sq(P0)+t*e*U1;
 T Zh=v*L0-N*g;
 T Xj=D*(1+j)*t*e*v*J;
 T UDs;
 if(!irregular&&t.lo()>.03) UDs=D*U1/t;
 else if(!irregular&&wm.lo()>1.e-10)
   UDs=D*(t*e*sq(W)*.5*(inv(sq(root(1+v)+root(1+w*v)))+inv(sq(y+root(wm))))-a*e*(R+v*cp)*(R-v*cm));
 else UDs=-D*a*e*(R+v*cp)*(R-v*cm);
 T main=-p*UDs*L(-a*t*e*v2*U1);
 T A0=sq(P*v),r0=(w+P)*(inv(B)-t*e*W);
 T main2,main3;
 if(t.lo()>.04){
   main2=(a*sq(P0)*logcval(A0))/t;
   if(w.hi()*v.hi()<.998) main3=-D*X*W*w*.5*L(sq(w*v))/t;
   else {
    double l=clamp((w*v).lo(),0.,.9999);
    main3=-X*W*w*.5*D*L(sq(T(l)))/t;
   }
 }else{
   main2=X/sq(B)*(-1+z*.5+F*(t*e*W-H1*w))*logcval(A0);
   T r=(D.lo()>0)?r0*t*v2/D:T(0);
   main3=-X*W*w*.5*r0*v2*logdval(A0,r);
 }
 T orig=main+main2+main3;
 // Optional replacement by the upper-count tangent.
 T extra=0;
 if(K.c<.7&&H.c>.9){
  T pin=(H+t*K)/B0,k=H*X/B0,La=H*X/(B*B0);
  T Cc=(1-z*.5+F*H1-H*X*t*e/B0)/sq(B);
  T c1=inv(B)+pin-t*e*W,c2=k/B+pin-t*e*W;
  T v0=v*.5;
  T cmin=(c2.lo()>=0)?c1:c1+T::hull(min(0.,(c2*v).lo()),0);
  T q0=Cc;
  if(cmin.lo()>0)extra=D*X*(q0*.5-La*cmin*v/((1+v0)*(1+w*v0)*(1+P*v0)*(1+k*v0)*6));
  if(t.lo()>.65&&e.lo()>.5){
    auto hf=[&](T b){return L(-v*b)-Log2(-v*b);};
    T add=D*X*(P*hf(P)-k*hf(k)+.5*(hf(1)-w*hf(w)))/(sq(t)*t*e);
    if(add.hi()<extra.hi())extra=add;
  }
 }

 T meas=0;
 bool scaled=H.c<.02&&q.c<.24;
 T tj=2*D*e*J,t1=2*sq(Ld)/Yc-gt*mt;
 T av=a*v;

 T tg=av*g;
 check(tg.hi()<.75&&j.hi()<3&&j.lo()>.5&&Ep.n()<3&&J.n()<4&&N.n()<3&&
  Ld.n()<4&&gt.n()<3&&mt.n()<4&&g.n()<3&&Xj.n()<12&&Zh.n()<8&&t1.n()<30);

 T sr=2*Xj+Zh,gr=2*g;
 // In the thin region extract an explicit multiple of q before integration.
 if(scaled){
  check(J.hi()<0 && q.hi()<.33 && H.hi()<.03 && K.c==1);
  T Cq=-(H+t)*UDs*L(-a*t*e*v2*U1)+H*sq(P0)*logcval(A0)/t
          -tj*(.5+q*T(1./6,1.e-15)+2*H*(1-J));
  check(Cq.hi()<0);
  orig=T(Cq.hi())*T(max(0.,q.lo()));
 }
 T I2;
 bool plus=(D.lo()>0&&a.c<.45);
 if(plus)I2=inv(D);
 for(auto &[Y,dY,E,Z0,m]: rows){
  T T0=q*Y;
  T R0=t*E, rE=R0*m*v*Ep;
  T A1=E*(t1+
     2*Z0*Ep*(sr+R0*Zh+Ep*(R0*D-R0*m*v*(Xj+R0*Zh))));
  T Lb=T0*e*v*J+j*Z0*E*Ep*(2-rE);
  T Kb=gr*(T0+Z0*R0*(2-rE));
  A1=A1+(-2*t*j*D*sq(Lb)*expc2(av*t*Lb)+E*N*sq(Kb)*expc2(av*Kb));
  T A=tj*(1-j*Z0)+m*A1;
  T V0=scaled?tj+A1:A;
  if(plus&&Y.c<24){
   // Optional negative log remainder.
   T C=v*A*I2-2*Z0*E*Ep;
   T R2=m*t*R0;
   T b=R2*v*C;
   if(b.lo()>-.9){
    T u0=D*(scaled?t*R0:R2)*sq(C)*Log2(-b);
    if(u0.lo()>0||u0.r<.002)V0=V0-u0;
   }
  }
  meas=meas+integ((scaled?m*V0:V0)*dY,1);
 }
 meas.r=up(meas.r+(scaled?H.n():1.)*1.e-12);
 T total=orig+meas;
 return {total,extra,(int)rows.size()};
}

// Differential enclosures in the critical corner.

struct V {
 T f,d;
 V():f(0),d(0){}
 V(double x):f(x),d(0){}
 V(T x):f(x),d(0){}
 V(T x,T y):f(x),d(y){}
};
inline V operator+(V a,V b){return {a.f+b.f,a.d+b.d};}
inline V operator-(V a,V b){return {a.f-b.f,a.d-b.d};}
inline V operator-(V a){return {-a.f,-a.d};}
inline V operator*(V a,V b){return {a.f*b.f,a.d*b.f+a.f*b.d};}
inline V inv(V a){T z=inv(a.f);return {z,(-a.d*z)*z};}
inline V operator/(V a,V b){return a*inv(b);}
inline V sq(V a){return {sq(a.f),2*a.f*a.d};}
inline V ex(V a){T z=ex(a.f);return {z,z*a.d};}
inline V root(V a){T z=root(a.f);return {z,a.d*.5/z};}
inline V L(V a){return {L(a.f),(inv(1-a.f)-Log2(a.f))*a.d};}
inline V expc(V a){T z=expc(a.f);return {z,(z-expc2(a.f))*a.d};}
inline V expc2(V a){T z=expc2(a.f);return {z,(z-2*special<3,false>(a.f))*a.d};}
inline V integ(V a,double r){return {integ(a.f,r),integ(a.d,r)};}
struct DR{V Y,E,m,dy;};
V critical(T aa,T hh,T vv,int n,int mode){
 V a=aa,t=1-a,h(hh,T(mode==0)),v(vv,T(mode==1)),v2=sq(v),q=a*h,e=1-q;
 V p=a+t*q,M=0,M2=0;
 vector<DR> rows;
 for(double l=0;l<224;){
  double r=min(224.,l+(1+l)*1.25/n);
  V Y=T::var(3,l,r),T0=q*Y,E=ex(-T0),dy=ex(-Y)*V(T((r-l)*.5,(r-l)*1.e-15));
  V m=inv(1+t*h*Y*expc(-T0));
  M=M+integ(Y*m*dy,1);
  M2=M2+integ(Y*m*dy*E,1);
  rows.push_back({Y,E,m,dy});
  l=r;
 }
 M=M+V(T(0,1.e-30),T(0,1.e-30));M2=M2+V(T(0,1.e-30),T(0,1.e-30));
 V Z=h*M,z=t*e*Z,X=1-z,B=1-a*z,F=1-(1+a)*z*.5;
 V den=1+t*sq(e)*M,H0=M*(1+t*h)/den;
 V H1=(aa.c<.5)?(H0-1)/t:(M2-M*(e+a*sq(e)))/(a*den);
 V W=2*H0*F/sq(B),R=W*.5-Z/B,P0=X/B,P=a*P0,w=1-sq(t)*e*W;
 V D=1-sq(P*v),cp=sq(t)*e*sq(W)*.5/sq(root(1+v)+root(1+w*v)),
    cm=sq(t)*e*sq(W)*.5/sq(root(1-v)+root(1-w*v));
 V U1=cp+cm-a*t*e*(R+v*cp)*(R-v*cm);
 V Hp=1+a*t*e*v*(R+v*cp);
 V N=1+a*t*e*v2*U1;
 V C0=((1-P*v)*cp+(1+P*v)*cm)*.5;
 V Yc=1+a*t*e*v2*(C0-P*R);
 V j=N/Yc, J=(-P*R+C0-U1)/Yc;
 V gt=P0-t*e*(R+v*cp);
 V g=gt/(1+P*v);
 V mt=P0-t*e*(R-v*cm);
 V Ep=gt/Hp;
 V Ld=(gt*(1-P*v)+mt*(1+P*v))*.5;
 V L0=a*sq(P0)+t*e*U1;
 V Zh=v*L0-N*g;
 V Xj=D*(1+j)*t*e*v*J;
 V UDs=D*(t*e*sq(W)*.5*(inv(sq(root(1+v)+root(1+w*v)))+inv(sq(root(1-v)+root(1-w*v))))-a*e*(R+v*cp)*(R-v*cm));
 V main=-p*UDs*L(-a*t*e*v2*U1);
 V main2=X/sq(B)*(-1+z*.5+F*(t*e*W-H1*w))*D*L(sq(P*v));
 V B0=X+t*(1+t*h),pin=(1+t*h)/B0,k=X/B0,La=X/(B*B0);
 V Cc=(1-z*.5+F*H1-X*t*e/B0)/sq(B);
 V c1=inv(B)+pin-t*e*W,c2=k/B+pin-t*e*W;
 check(c1.f.lo()>0 && (c1*.125+c2*v).f.lo()>0);
 V extra=D*X*(Cc*.5-La*c1*.875*v/(sq(sq(1+v*.5))*6));
 V meas=0;
 V tj=2*D*e*J,t1=2*sq(Ld)/Yc-gt*mt;
 V av=a*v;
 V sr=2*Xj+Zh,gr=2*g;
 for(auto &[Y,E,m,dY]:rows){
  V T0=q*Y,Z0=h*Y*m;
  V R0=t*E, rE=R0*m*v*Ep;
  V A=tj*(1-j*Z0)+m*E*(t1+
     2*Z0*Ep*(sr+R0*Zh+Ep*(R0*D-R0*m*v*(Xj+R0*Zh))));
  V Lb=T0*e*v*J+j*Z0*E*Ep*(2-rE);
  V Kb=gr*(T0+Z0*R0*(2-rE));
  A=A+m*(-2*t*j*D*sq(Lb)*expc2(av*t*Lb)+E*N*sq(Kb)*expc2(av*Kb));
  meas=meas+integ(A*dY,1);
 }
 for(auto it:{tj,j,t1,Ep,gt,mt,J,Zh,Xj,N,g}){
    check(it.f.n()<10&&it.d.n()<100);
 }
 return main+main2+extra+meas+V(T(0,1.e-12),T(0,1.e-12));
}


// Recursive verification. The indices are local to a run of this program.
struct Box {
 int side;
 double a,b,c,d,e,f;
 int dep;
};
struct Counts {
 long long tests=0,leaves=0,rows=0,failed=0;
 void add(Counts x){tests+=x.tests;leaves+=x.leaves;rows+=x.rows;failed+=x.failed;}
};
void solve(Box B,Counts& counts){
 auto [side,a,b,c,d,e,f,j]=B;
 double u=(a+b)*.5,w=(c+d)*.5,y=(e+f)*.5;
 double r=max({(b-a),(d-c),(f-e)});
 double sw=side?w:1.;
 int n=18;
 double crit=side?w+u:w+1-y;
 if(crit<.15)n=32;
 if(!side&&u<.085&&y<.4&&w<.6)n=52;
 if(crit<.05)n=50;
 if(crit<.02)n=64;
 if(crit<.006)n=96;
 if(side&&w<.02)n=28;
 if(r<=.1250001 && d-c<=sw*1.01){
  for(int rep=1;rep<=3;rep+=2)try {
    counts.tests++;
    feclearexcept(FE_ALL_EXCEPT);
    Domain D(side,T::var(0,a,b),T::var(1,c,d),n*rep);
    auto s=calc(D,T::var(2,e,f));
    counts.rows+=s.n;
    T t=s.total;
    if((t+s.extra).hi()<t.hi())t=t+s.extra;
    double x=t.hi();
    if(isfinite(x)&&x<0 && !fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW)){
       counts.leaves++;return;
    }
    if(!(r<.01 && t.r>0 && -t.c>t.d1()+t.d2() && t.r<5*(-t.c) && t.r>.5*(-t.c)))break;
  }catch(Split){break;}
 }
 if(j>=34){
  if(!counts.failed)fprintf(stderr,"unresolved %d %.13g %.13g %.13g\n",side,u,w,y);
  counts.failed++;
  return;
 }
 double wa=(b-a),wh=(d-c)/sw,wy=(f-e);
 if(side&&w<.1)wh*=.15;
 if(side&&w<.02)wa*=2;
 if(!side&&w<.05)wh*=2;
 if(side&&d-c>sw*1.01)wh+=2;
 if(!side&&w<.015&&y>.98)wa*=.5;
 Box C=B;B.dep=C.dep=j+1;
 if(wa>=wh&&wa>=wy){B.b=C.a=u;}
 else if(wh>=wy){B.d=C.c=w;}
 else {B.f=C.e=y;}
 solve(B,counts);solve(C,counts);
}
int main(){
 static_assert(numeric_limits<double>::is_iec559&&numeric_limits<double>::digits==53);
 if(fegetround()!=FE_TONEAREST)return 2;
 // The critical corner. 1-(63/64)^2 < 1/32.
 const int N=64,B=4,C=2;
 double max0=-1.e9,max1=-1.e9;
 int fail=0;
 #pragma omp parallel for reduction(max:max0,max1) reduction(+:fail) schedule(dynamic)
 for(int i=0;i<N;i++)for(int j=0;j<B;j++)for(int k=0;k<C;k++)try{
   feclearexcept(FE_ALL_EXCEPT);
   auto a=T::var(0,double(i)/N,double(i+1)/N),h=T::var(1,double(j)/(64*B),double(j+1)/(64*B)),v=T::var(2,double(k)/(32*C),double(k+1)/(32*C));
   V z=critical(a,h,v,40,0),y=critical(a,h,v,40,1);
   double u=z.d.hi(),w=y.d.hi();
   if(!(isfinite(u)&&isfinite(w)&&u<0&&w<0) || fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW))fail++;
   max0=max(max0,u);max1=max(max1,w);
 }catch(Split){fail++;}
 printf("critical boxes %d largest derivative bounds %a %a failed %d\n",N*B*C,max0,max1,fail);
 for(int group=0;group<=2;group++){
  vector<Box> boxes;
  // Chart 0 uses a,q/a. Chart 1 uses q,a/q.
  for(int i=0;i<16;i++)for(int k=0;k<16;k++){
   auto add=[&](double c,double d,double e,double f){
    boxes.push_back({int(group>0),i/16.,(i+1)/16.,c,d,e,f,12});
   };
   if(group==0){
     for(int j=1;j<=16;j++){
       double c=j==1?1./64:(j-1)/16.;
       add(c,j/16.,k/16.,(k+1)/16.);
     }
     add(0.,1./64,k/16.,min((k+1)/16.,63./64));
   }else if(group==1){
     for(int j=1;j<=16;j++)add(j==1?1./64:(j-1)/16.,j/16.,k/16.,(k+1)/16.);
   }else{
     for(int j=6;j<68;j++)add(ldexp(1.,-j-1),ldexp(1.,-j),k/16.,(k+1)/16.);
   }
  }
  vector<Counts> parts(boxes.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t i=0;i<boxes.size();i++)solve(boxes[i],parts[i]);
  Counts s;
  for(auto x:parts)s.add(x);
  printf("group %d initial %zu tests %lld accepted leaves %lld integration intervals %lld failed %lld\n",group,boxes.size(),s.tests,s.leaves,s.rows,s.failed);
  if(s.failed)fail++;
  fflush(stdout);
 }
 puts(fail?"FAILED":"PASS");
 return fail?1:0;
}
