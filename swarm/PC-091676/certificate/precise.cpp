// Standalone fixed-point verifier. Require g++ -std=c++17 -O3 -fwrapv.
// No libm, floating point or external interval library enters the decisions.
// Interval endpoints are integers in units 2^-42. Failed range checks abort.
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cstdlib>
#include <vector>
using namespace std;
using Z=long long;
using W=__int128_t;
constexpr int bits=42;
constexpr Z S=Z(1)<<bits, LIMIT=Z(1)<<60;
void require(bool c){if(!c){cerr<<"verification failure\n";abort();}}
Z ck(W x){require(x>=-LIMIT && x<=LIMIT);return Z(x);}
Z floorDiv(W x, Z y){require(y>0);return ck(x>=0?x/y:-((-x+y-1)/y));}
Z ceilDiv(W x, Z y){return -floorDiv(-x,y);}
Z down(W x){ // floor after division by 2^bits, shifting nonnegative integers only
    return ck(x>=0?(x>>bits):-((-x+S-1)>>bits));
}
Z up(W x){return -down(-x);}
Z posprod(Z x,Z y){return ck((W(x)*y+S-1)>>bits);} // x,y >=0
struct I{
    Z l,r;
    static I raw(Z l,Z r){require(l<=r && l>=-LIMIT && r<=LIMIT); I x;x.l=l;x.r=r;return x;}
    I(int x=0):l(ck(W(x)*S)),r(l){}
    Z mag()const{return max(-l,r);}
};
I rat(Z x,Z y){return I::raw(floorDiv(W(x)*S,y),ceilDiv(W(x)*S,y));}
I at(Z x){return I::raw(x,x);}
I operator-(I x){return I::raw(-x.r,-x.l);}
I operator+(I a,I b){return I::raw(a.l+b.l,a.r+b.r);}
I operator-(I a,I b){return I::raw(a.l-b.r,a.r-b.l);}
I operator*(I a,I b){
    W u=W(a.l)*b.l,v=W(a.l)*b.r,w=W(a.r)*b.l,t=W(a.r)*b.r;
    return I::raw(down(min(min(u,v),min(w,t))),up(max(max(u,v),max(w,t))));
}
I inv(I a){require(a.l>0);return I::raw(floorDiv(W(S)*S,a.r),ceilDiv(W(S)*S,a.l));}
I operator/(I a,I b){return a*inv(b);}
I logsmall(I p){ // log on [1,2] via 2*atanh((p-1)/(p+1))
    I t=(p-1)/(p+1),h=t*t,a=0;
    for(int j=17;j>=0;j--)a=rat(2,2*j+1)+h*a;
    // remainder <= 2*(1/3)^37/(37*(1-1/9)) < 2^-42
    return t*a+I::raw(-1,1);
}
I logpoint(Z p){
    require(p>0);
    int e=0;I v=at(p);
    while(v.r<S){v=v+v;e--;}
    while(v.r>2*S){v=v*rat(1,2);e++;}
    // True reduced argument is in [1,2]. Tighten outward-rounded enclosure.
    v=I::raw(max(v.l,S),min(v.r,2*S));
    static const I log2=logsmall(I(2));
    return logsmall(v)+e*log2;
}
I logI(I p){
    return I::raw(logpoint(p.l).l,logpoint(p.r).r);
}

// Quadratic enclosure. Value A+B*s+C*t+U*s*s+V*s*t+W*t*t +/- E/S.
// The two local variables s,t range independently through [-1,1].
struct J{
    I a,x,y,xx,xy,yy;
    Z E;
    J(int n=0):a(n),E(0){}
    J(I a,I x=0,I y=0,I u=0,I v=0,I w=0,Z e=0):a(a),x(x),y(y),xx(u),xy(v),yy(w),E(ck(e)){require(e>=0);}
    Z lin()const{return ck(x.mag()+y.mag());}
    Z rest()const{return ck(xx.mag()+xy.mag()+yy.mag()+E);}
    Z rad()const{return ck(lin()+rest());}
    Z mag()const{return ck(a.mag()+rad());}
    I range()const{Z h=rad();return I::raw(a.l-h,a.r+h);}
};
J operator-(J p){return J(-p.a,-p.x,-p.y,-p.xx,-p.xy,-p.yy,p.E);}
J operator+(J p,J q){
    return J(p.a+q.a,p.x+q.x,p.y+q.y,p.xx+q.xx,p.xy+q.xy,p.yy+q.yy,p.E+q.E);
}
J operator-(J p,J q){return p+(-q);}
J operator*(J p,J q){
    Z r=posprod(p.a.mag(),q.E)+posprod(q.a.mag(),p.E)+
        posprod(p.rest(),q.rad())+posprod(p.lin(),q.rest());
    return J(p.a*q.a,p.a*q.x+p.x*q.a,p.a*q.y+p.y*q.a,
        p.a*q.xx+p.xx*q.a+p.x*q.x,
        p.a*q.xy+p.xy*q.a+p.x*q.y+p.y*q.x,
        p.a*q.yy+p.yy*q.a+p.y*q.y,r);
}
J unaryJ(J p,I val,I d,I b,I cubic){
    Z r=p.rad();
    Z R=posprod(d.mag(),p.E)+posprod(b.mag(),posprod(p.rest(),r+p.lin()))
                       +posprod(cubic.mag(),posprod(r,posprod(r,r)));
    return J(val,d*p.x,d*p.y,d*p.xx+b*p.x*p.x,
           d*p.xy+I(2)*b*p.x*p.y,d*p.yy+b*p.y*p.y,R);
}
J recip(J p){
    I d=inv(p.a),m=inv(at(p.range().l));
    return unaryJ(p,d,-d*d,d*d*d,m*m*m*m);
}
J halfLog(J p){
    I d=inv(p.a),m=inv(at(p.range().l));
    return unaryJ(p,rat(1,2)*logI(p.a),rat(1,2)*d,-rat(1,4)*d*d,rat(1,6)*m*m*m);
}
template<class T> struct C{
    T x,y;
    C(T x=0,T y=0):x(x),y(y){}
};
template<class T>C<T> operator+(C<T> a,C<T>b){return {a.x+b.x,a.y+b.y};}
template<class T>C<T> operator-(C<T> a,C<T>b){return {a.x-b.x,a.y-b.y};}
template<class T>C<T> operator*(C<T>a,C<T>b){return {a.x*b.x-a.y*b.y,a.y*b.x+a.x*b.y};}
template<class T>C<T> operator*(C<T>a,T b){return {a.x*b,a.y*b};}
template<class T>C<T> conj(C<T> a){return {a.x,-a.y};}
template<class T>T norm(C<T> a){return a.x*a.x+a.y*a.y;}
using CI=C<I>;using CJ=C<J>;
CJ constant(CI a){return {J(a.x),J(a.y)};}
constexpr int D=12;
const I a=rat(1,5),half=rat(1,2);
const I loga=logI(a);
struct Poly {
    CI c[D+1][D/2+5];
    int ext=0;
    void read(){
        for(int m=0;m<=D;m++)for(int k=0;k<=(D-m)/2;k++){
            Z x=0,y=0;
            cin>>x;if(m)cin>>y;
            require(cin.good() && -100000000000000LL<x && x<100000000000000LL && -100000000000000LL<y && y<100000000000000LL);
            c[m][k]={rat(x,1000000000000LL),rat(-y,1000000000000LL)};
        }
    }
    J eval(CJ z,J t)const{
        CJ q;
        for(int m=D;m>=0;m--){
            int k=(D-m)/2+ext;
            CJ p=constant(c[m][k]);
            while(--k>=0)p=p*t+constant(c[m][k]);
            q=q*z+p;
        }
        return q.x;
    }
};
struct Patch {
    Poly U,P,self;
    CI mom[D+1];
    void read(){
        U.read();P.read();self.ext=3;
        for(int m=0;m<=D;m++){
            CI c[D/2+4];
            for(int k=0;k<=(D-m)/2;k++){
                CI p=P.c[m][k];
                c[k]=c[k]+p*I(3);c[k+1]=c[k+1]-p*I(6);c[k+2]=c[k+2]+p*I(3);
            }
            for(int k=0;k<=(D-m)/2+2;k++){
                CI p=c[k];
                mom[m]=mom[m]+conj(p)*rat(1,(m?2:1)*(m+k+1));
                self.c[m][k+1]=p*rat(1,2*(k+1)*(m+k+1));
                self.c[m][0]=self.c[m][0]-p*rat(1,2*(k+1)*(m?m:k+1));
            }
        }
        self.c[0][0].x=self.c[0][0].x+mom[0].x*loga;
    }
    J outer(CJ offset,J n2,J L,bool image)const{
        CJ z=conj(offset)*(J(a)*recip(n2)),q;
        for(int m=D;m>=1;m--){
            CI p=image?conj(mom[m]):mom[m];
            q=q*z+constant(p*rat(1,m));
        }
        return L*J(mom[0].x)-(q*z).x;
    }
};

I clip(I y){return I::raw(clamp(y.l,Z(0),S),clamp(y.r,Z(0),S));}
I bump(I x,bool cdf,I flat=0,I width=half){
    I u=I::raw(max(Z(0),max(x.l,-x.r)),x.mag());
    I y=clip((u-flat)/width),y3=y*y*y;
    if(!cdf)return 1-y3*(10-y*(15-6*y));
    I r=I::raw(min(u.l,flat.l),min(u.r,flat.r))+width*y*(1-y3*(rat(5,2)-y*(3-y)));
    if(x.l<0 && x.r>0) r=I::raw(-r.mag(),r.mag());
    else if(x.r<=0)r=-r;
    return flat+width*half+r;
}
const int base[]={82,88,76},addit[]={11,13,14},shift[]={57,-48,31};
const int cycle[3][3]={{-1,1,0},{1,0,-1},{0,-1,1}};
I rho(I x,int j,int sign,bool cdf){
    I out=rat(base[j],1000)*bump(x,cdf,rat(165,100),rat(7,10))
        +rat(addit[j],1000)*bump(x-rat(shift[j],100),cdf);
    for(int k=0;k<3;k++)if(cycle[j][k])out=out+rat(sign*66*cycle[j][k],1000)*bump(x-(k-1),cdf);
    return out;
}
I slope(I x,I flat=0,I width=half){
    I u=I::raw(max(Z(0),max(x.l,-x.r)),x.mag());
    I y=clip((u-flat)/width);
    I f=I(30)*y*y*(1-y)*(1-y)/width;
    if(x.l>=0)return -f;
    if(x.r<=0)return f;
    return I::raw(-f.mag(),f.mag());
}
I Drho(I x,int j,int sign){
    I out=rat(base[j],1000)*slope(x,rat(165,100),rat(7,10))
        +rat(addit[j],1000)*slope(x-rat(shift[j],100));
    for(int k=0;k<3;k++)if(cycle[j][k])out=out+rat(sign*66*cycle[j][k],1000)*slope(x-(k-1));
    return out;
}
J F0(J x,int j,int sign){
    // |rho''| <= .167*6/.5^2 < 6.
    return unaryJ(x,rho(x.a,j,sign,true),rho(x.a,j,sign,false),Drho(x.a,j,sign)*half,I(1));
}
int main(int argc,char**argv){
    int d;cin>>d;require(d==D);
    int N=argc>1?atoi(argv[1]):256;
    require(N>=64 && N<=2048 && (N&(N-1))==0);
    cout<<"Grid "<<N<<", endpoints in units of 1/"<<S<<"\n";
    I delta=0, spec=0;
    Z maxfill=0;
    for(int sign:{1,-1})for(int X=-1;X<=1;X++){
        Patch patch[3];
        for(auto &p:patch)p.read();
        I mass=0,err=0,count=0;
        for(int i=0;i<3;i++){
            mass=mass+patch[i].mom[0].x+a*patch[i].mom[1].y;
            if((i==2 && X<=0)||(i==0 && X>=0))count=count+patch[i].mom[0].x;
            for(int l=0;l<N;l++)for(int k=0;k<N;k++){
                int x=2*l+1-N,y=2*k+1-N;
                int d1=max(0,abs(x)-1),d2=max(0,abs(y)-1),r2=d1*d1+d2*d2;
                if(r2>=N*N)continue;
                CJ z{J(rat(x,N),rat(1,N),0),J(rat(y,N),0,rat(1,N))};
                J t=norm(z);
                CJ p=z*J(a)+CJ(J(rat(i-1,2)),1);
                J u=patch[i].U.eval(z,t),P=patch[i].P.eval(z,t);
                J Q=p.y*(u-J(2)*p.x-J(X));
                I gmin=100,gmax=0,fill=0;
                J err1; I greens[3];
                for(int j=0;j<3;j++){
                    CJ center(J(rat(j-1,2)),J(1)),b=p-conj(center);
                    J b2=norm(b),L1=halfLog(b2),L2,F2;
                    J F1=patch[j].outer(b,b2,L1,true);
                    if(i==j){
                        L2=J(loga)+J(rat(3,2))*(t-J(1))-J(rat(3,4))*(t*t-J(1))+J(rat(1,6))*(t*t*t-J(1));
                        F2=patch[j].self.eval(z,t);
                    }else{
                        CJ off=p-center;
                        J n2=norm(off);
                        L2=halfLog(n2);
                        F2=patch[j].outer(off,n2,L2,false);
                    }
                    J g=L1-L2,own=F0(u,j,sign);
                    Q=Q+F1-F2-g*own;
                    if(i==j)err1=P-own;
                    I gbar=g.range();greens[j]=gbar;
                    require(gbar.l>0);
                    gmin=at(min(gmin.l,gbar.l));gmax=at(max(gmax.r,gbar.r));
                    fill=fill+rat(base[j]+addit[j],1000)*gbar;
                }
                fill=(fill+rat(66,1000)*(gmax-gmin))/p.y.range();
                maxfill=max(maxfill,fill.r);
                require(fill.r<=rat(3,4).l);
                // h0' >= 1/4 on the full spectral support, as checked above and
                // over all other squares of the verifier. Thus the effective x
                // between u and h0^{-1}(hhat-vT) differs from u by <=4|Q|/eta.
                Z move=(I(4)*at(Q.mag())/p.y.range()).r;
                Z dr=(rat(628,1000)*at(ck(move+u.rad()))).r;
                I diam=I::raw(-dr,dr);
                I pot=0,local=0;
                for(int j=0;j<3;j++){
                    I v=rho(u.a,j,sign,false)+diam;
                    v=I::raw(max(v.l,Z(0)),min(v.r,rat(167,1000).r));
                    pot=pot+greens[j]*v;
                    if(j==i)local=v;
                }
                I den=1-pot/p.y.range();
                den=I::raw(max(S/4,den.l),min(S,den.r));
                I slopeHere=local/den;
                J residual=p.y*err1+J(slopeHere)*Q;
                I bound=at(residual.mag());
                I remaining=1-rat(r2,N*N);
                // int g dA <= 3/pi * remaining^2 * area, use pi>3
                err=err+bound*remaining*remaining*rat(4,N*N);
            }
        }
        I value=4*mass+I::raw(-4*err.r,4*err.r);
        cout<<"sign "<<sign<<" X "<<X<<" intensity CDF "<<value.l<<" "<<value.r<<"\n";
        delta=delta+(sign*(X==0?2:-1))*value;
        I countError=err*rat(5,4);
        I term=count+I::raw(-countError.r,countError.r);
        cout<<"population "<<term.l<<" "<<term.r<<"\n";
        spec=spec+(sign*(X==0?1:-1))*term;
    }
    cout<<"max launch Kf bound "<<maxfill<<"/"<<S<<"\ncontrast "<<delta.l<<" "<<delta.r<<"\n";
    for(int q=1000;q>=0;q--)if(delta.l>=rat(q,1000).r){
        cout<<"proved contrast >= "<<q<<"/1000\n";break;
    }
    for(int q=0;q<=1000;q++)if(delta.r<=rat(q,1000).l){
        cout<<"proved contrast <= "<<q<<"/1000\n";break;
    }
    cout<<"population contrast "<<spec.l<<" "<<spec.r<<"\n";
    for(int q=1000;q>=0;q--)if(spec.l>=rat(q,10000).r){
        cout<<"proved population contrast >= "<<q<<"/10000\n";break;
    }
    for(int q=0;q<=1000;q++)if(spec.r<=rat(q,10000).l){
        cout<<"proved population contrast <= "<<q<<"/10000\n";break;
    }
    require(spec.l>rat(7,100).r && spec.r<rat(1,10).l);
    require(delta.l>rat(2,5).r && delta.r<rat(1,2).l);
    cout<<"PASS\n";
}
