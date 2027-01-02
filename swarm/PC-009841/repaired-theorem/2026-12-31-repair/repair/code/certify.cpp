// Strict inequality in app_cert.tex. Independent inclusion arithmetic.
// The real expressions and box traversal from struct Row onward are adapted
// from Schuture/physics-commons-solutions, 275b912ae8ae748c3d1e3f2d6c4f5df27365a2e1,
// swarm/PC-009841/spin_bound.cpp. Compile as described in README.md.
#include <limits>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <vector>
#include <cfenv>
#include <exception>
#include <omp.h>
#include <xmmintrin.h>
#include <cfloat>
using namespace std;
struct Split {};
inline void check(bool b){if(!b)throw Split{};}
static_assert(FLT_EVAL_METHOD==0 && sizeof(double)==8);
inline double up(double x){
 uint64_t u;memcpy(&u,&x,8);
 if(abs(x)<1.e-125)return 1.e-125;
 u+=(x>0.?1ULL:~0ULL);memcpy(&x,&u,8);return x;
}
inline double dn(double x){return -up(-x);}
inline double add(double x,double y){return up(x+y);}
inline double mul(double x,double y){return up(x*y);}
struct I{
 double a,b;
 I():a(0),b(0){}
 I(double x):a(x),b(x){}
 I(double x,double y):a(x),b(y){}
 double n()const{return max(-a,b);}
 double mid()const{return (a+b)*.5;}
};
inline I operator-(I x){return I(-x.b,-x.a);}
inline I operator+(I x,I y){return I(dn(x.a+y.a),up(x.b+y.b));}
inline I operator-(I x,I y){return x+(-y);}
inline I operator*(I x,I y){
 double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;
 return I(dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d))));
}
inline I operator/(I x,I y){
 check(y.a>0||y.b<0);
 return x*I(dn(1/y.b),up(1/y.a));
}
inline I isqrt(I x){check(x.a>0);return I(dn(sqrt(x.a)),up(sqrt(x.b)));}
struct T{
 I c,l[4],q[10];double r;
 T():T(0.){}
 T(double x):c(x),l{},q{},r(0){}
 T(double x,double err):c(x),l{},q{},r(err){}
 static T box(I x){T t;t.c=x;return t;}
 static T hull(double a,double b){check(a<=b);return box(I(a,b));}
 static T var(int i,double a,double b){T t=box((I(a)+b)*.5);t.l[i]=(I(b)-a)*.5;return t;}
 double d1()const{return add(add(l[0].n(),l[1].n()),add(l[2].n(),l[3].n()));}
 double d2()const{double z=0;for(I y:q)z=add(z,y.n());return z;}
 double d()const{return add(add(d1(),d2()),r);}
 double n()const{return add(c.n(),d());}
 double hi()const{return add(c.b,d());}
 double lo()const{return dn(c.a-d());}
};
inline T operator-(T x){x.c=-x.c; for(I& y:x.l)y=-y;for(I& y:x.q)y=-y;return x;}
inline T operator+(const T&x,const T&y){
 T t;t.c=x.c+y.c;for(int i=0;i<4;i++)t.l[i]=x.l[i]+y.l[i];
 for(int i=0;i<10;i++)t.q[i]=x.q[i]+y.q[i];t.r=add(x.r,y.r);return t;
}
inline T operator-(const T&x,const T&y){return x+(-y);}
inline T scale(T x,I b){
 x.c=x.c*b; for(I& y:x.l)y=y*b;for(I& y:x.q)y=y*b;x.r=mul(x.r,b.n());return x;
}
inline T operator*(T a,double b){return scale(a,I(b));}
inline T operator*(double b,T a){return a*b;}
inline T operator*(const T&x,const T&y){
 T s;s.c=x.c*y.c;
 for(int i=0;i<4;i++)s.l[i]=x.c*y.l[i]+x.l[i]*y.c;
 int k=0;
 for(int i=0;i<4;i++)for(int j=i;j<4;j++,k++){
   I a=x.l[i]*y.l[j];if(i!=j)a=a+x.l[j]*y.l[i];
   s.q[k]=x.q[k]*y.c+y.q[k]*x.c+a;
 }
 double f=x.d1(),g=y.d1(),h=x.d2(),j=y.d2();
 s.r=add(add(mul(x.r,add(add(y.c.n(),g),add(j,y.r))),mul(y.r,add(add(x.c.n(),f),h))),
         add(mul(h,add(g,j)),mul(f,j)));
 return s;
}
inline T sq(const T& a){return a*a;}
inline T unary(const T&a,I x,I y,I z,double w){
 check(a.n()<1e28);
 T s;s.c=x;
 for(int i=0;i<4;i++)s.l[i]=y*a.l[i];
 int k=0;for(int i=0;i<4;i++)for(int j=i;j<4;j++,k++)
  s.q[k]=y*a.q[k]+(i==j?z:2*z)*a.l[i]*a.l[j];
 double f=a.d1(),g=add(a.d2(),a.r),d=add(f,g);
 s.r=add(mul(y.n(),a.r),add(mul(z.n(),mul(g,add(mul(2,f),g))),mul(w,mul(d,mul(d,d)))));
 return s;
}
inline T inv(const T&a){
 double m=a.lo();check(m>0);
 I y=1/a.c;check(y.b<1.e26);
 return unary(a,y,-y*y,y*y*y,(y*y*y/m).b);
}
inline T operator/(const T&a,const T&b){return a*inv(b);}
inline T root(const T&a){
 I x=a.c;check(a.lo()>0&&x.a>1.e-40);
 I y=isqrt(x),z=.5/y;
 return unary(a,y,z,-.25*z/x,(.75*z/(x*x)).b);
}
inline I iexp(I x){
 check(x.a>=-700&&x.b<650);
 int j=0;while(x.n()>.125){j++;x=x*.5;}
 I s=1;for(int k=16;k;k--)s=1+s*x/k;
 s=s+I(-1.e-27,1.e-27);
 while(j--)s=s*s;
 return s;
}
inline I lognear(double y){
 I z=(I(y)-1)/(I(y)+1),s=0,z2=z*z;
 for(int k=43;k>=1;k-=2)s=s*z2+I(1)/k;
 return 2*z*s+I(-1e-21,1e-21);
}
inline I lnpt(double x){
 check(x>1.e-100&&x<1.e100);int k;double y=frexp(x,&k);
 return (k-1)*lognear(2)+lognear(2*y);
}
inline I ilog(I x){return I(lnpt(x.a).a,lnpt(x.b).b);}
inline T ex(const T&a){
 I x=iexp(a.c);return unary(a,x,x,x*.5,(iexp(a.hi())/6).b);
}
template<int i,bool logarithm> inline T special(const T&a){
 I x=a.c;double b=a.hi();if constexpr(logarithm)check(b<1.);
 I y,z,w;
 if(x.n()<=.5){
   if constexpr(logarithm){
     for(int k=54;k>=0;k--){w=w*x+z;z=z*x+y;y=y*x+I(1)/(k+i);}
   }else{
     y=1;for(int k=18;k>i;k--){w=(w*x+z)/k;z=(z*x+y)/k;y=y*x/k+1;}
     int d=i==3?6:i==2?2:1;
     y=y/d;z=z/d;w=w/d;
   }
   I tail(-1e-13,1e-13); y=y+tail;z=z+tail;w=w+tail;
 }else{
   if constexpr(logarithm){y=-ilog(1-x);z=1/(1-x);w=.5*z*z;}
   else{y=z=iexp(x);w=.5*y;}
   for(int k=0;k<i;k++){
     if constexpr(logarithm){if(k>0)y=y-1;}
     else y=y-(k==2?.5:1);
     y=y/x;z=(z-y)/x;w=(w-z)/x;
   }
 }
 double rem;
 if constexpr(logarithm)rem=(I(w.n())/(I(1)-b)).b;
 else rem=(I(max(1.,iexp(b).b))/(i==1?24:120)).b;
 return unary(a,y,z,w,rem);
}
inline T expc(T a){return special<1,false>(a);}
inline T expc2(T a){return special<2,false>(a);}
inline T L(T a){return special<1,true>(a);}
inline T Log2(T a){return special<2,true>(a);}
inline T integ(T f,I rad){
 f.c=f.c+f.q[9]/3;f.l[3]=0;f.q[3]=f.q[6]=f.q[8]=f.q[9]=0;
 return scale(f,rad*2.);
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
   double step=(l+max(1.e-25,H.c.mid()))*1.25/n;
   double r=min(end,l+step);
   check(r>l);T y=T::var(3,l,r), T0=q*y,E=ex(-T0),w=ex(-y)*T(1,1.e-15);
   T di;
   if(T0.c.mid()<.7)di=inv(H+t*K*y*expc(-T0));
   else di=chi/(1-t*E);
   T g=w*y*di;
   M=M+integ(g,(I(r)-l)*.5);N=N+integ(g*E,(I(r)-l)*.5);
   rows.push_back({y,scale(w,(I(r)-l)*.5),E,K*y*di,H*di});
   l=r;
  }
  M.r=up(M.r+1.e-30);N.r=up(N.r+1.e-30);
  Z=K*M;z=t*e*Z;X=1-z;
  T chiB=1+H*t*sq(e)*M;
  H0=M*(H+t*K)/chiB;
  H1=(t.c.mid()>.55)?(H0-1)/t:(N-(e+a*sq(e))*M)/(chi*chiB);
  B=1-a*z; F=1-(1+a)*z*.5;W=2*H0*F/sq(B);R=W*.5-Z/B;
  P0=X/B;P=a*P0;B0=H*X+t*(H+t*K);
 }
};
inline T logcval(T u){
 if(u.hi()<.995)return (1-u)*L(u);
 double l=clamp(u.lo(),0.,.99999999999999);
 return T::hull(0,((I(1)-l)*L(T(l)).hi()).b);
}
inline T logdval(T u,T r){
 T H;
 if(u.hi()<.995)H=L(u)-Log2(u);
 else {double l=clamp(u.lo(),0.,.99999999999999); H=T::hull((L(T(l))-Log2(T(l))).lo(),1);}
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
   if(mul(w.hi(),v.hi())<.998) main3=-D*X*W*w*.5*L(sq(w*v))/t;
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
 if(K.c.mid()<.7&&H.c.mid()>.9){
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
 bool scaled=H.c.mid()<.02&&q.c.mid()<.24;
 T tj=2*D*e*J,t1=2*sq(Ld)/Yc-gt*mt;
 T av=a*v;

 T tg=av*g;
 check(tg.hi()<.75&&j.hi()<3&&j.lo()>.5&&Ep.n()<3&&J.n()<4&&N.n()<3&&
  Ld.n()<4&&gt.n()<3&&mt.n()<4&&g.n()<3&&Xj.n()<12&&Zh.n()<8&&t1.n()<30);

 T sr=2*Xj+Zh,gr=2*g;
 // In the thin region extract an explicit multiple of q before integration.
 if(scaled){
  check(J.hi()<0 && q.hi()<.33 && H.hi()<.03 && K.c.a==1&&K.c.b==1);
  T Cq=-(H+t)*UDs*L(-a*t*e*v2*U1)+H*sq(P0)*logcval(A0)/t
          -tj*(.5+q*T::box(I(1)/6)+2*H*(1-J));
  check(Cq.hi()<0);
  orig=T(Cq.hi())*T(max(0.,q.lo()));
 }
 T I2;
 bool plus=(D.lo()>0&&a.c.mid()<.45);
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
  if(plus&&Y.c.mid()<24){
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
 meas.r=add(meas.r,mul((scaled?H.n():1.),1.e-12));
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
inline V integ(V a,double r){return {integ(a.f,I(r)),integ(a.d,I(r))};}
struct DR{V Y,E,m,dy;};
V critical(T aa,T hh,T vv,int n,int mode){
 V a=aa,t=1-a,h(hh,T(mode==0)),v(vv,T(mode==1)),v2=sq(v),q=a*h,e=1-q;
 V p=a+t*q,M=0,M2=0;
 vector<DR> rows;
 for(double l=0;l<224;){
  double r=min(224.,l+(1+l)*1.25/n);
  check(r>l);V Y=T::var(3,l,r),T0=q*Y,E=ex(-T0),dy=ex(-Y)*V(T::box((I(r)-l)*.5));
  V m=inv(1+t*h*Y*expc(-T0));
  M=M+integ(Y*m*dy,1);
  M2=M2+integ(Y*m*dy*E,1);
  rows.push_back({Y,E,m,dy});
  l=r;
 }
 M=M+V(T(0,1.e-30),T(0,1.e-30));M2=M2+V(T(0,1.e-30),T(0,1.e-30));
 V Z=h*M,z=t*e*Z,X=1-z,B=1-a*z,F=1-(1+a)*z*.5;
 V den=1+t*sq(e)*M,H0=M*(1+t*h)/den;
 V H1=(aa.c.mid()<.5)?(H0-1)/t:(M2-M*(e+a*sq(e)))/(a*den);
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
 double worst=-1.e90;long long tests=0,leaves=0,rows=0,failed=0;
 void add(Counts x){worst=max(worst,x.worst);tests+=x.tests;leaves+=x.leaves;rows+=x.rows;failed+=x.failed;}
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
       counts.worst=max(counts.worst,x);counts.leaves++;return;
    }
    if(!(r<.01 && t.r>0 && -t.c.mid()>t.d1()+t.d2() && t.r<5*(-t.c.mid()) && t.r>.5*(-t.c.mid())))break;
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
 #pragma omp parallel
 {
 if(fegetround()!=FE_TONEAREST||(_mm_getcsr() & 0xe040U)!=0)abort();
 }
 double start=omp_get_wtime();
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
 fflush(stdout);for(int group=0;group<=2;group++){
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
  printf("largest upper %a elapsed %.2fs\n",s.worst,omp_get_wtime()-start);if(s.failed)fail++;
  fflush(stdout);
 }
 puts(fail?"FAILED":"PASS");
 return fail?1:0;
}
