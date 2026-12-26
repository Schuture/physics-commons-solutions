#include <bits/stdc++.h>
using namespace std;
double A=.30,k=.258,x=.4995,dx=.00051,P=512,s=1.,u=.1799,t=.36,D=1048576.,C=1.25,kbeta=1;
double m(double d){
 double r=t/(1+t);
 return max(0.,(d+(1+1/t)*A*A/u-u*(1-r/4))/(d*d-d*u+A*A/t+r*u*u/4));
}
const double pi=acos(-1.);
struct H{
    vector<double> y={0.}; int b1,b2,b3,b4,b5,b6,b7;
    H(double D){
     auto add=[&](int n,double dh){
        int ct=int(n/dh);
        while(y.back()<n)y.push_back(y.back()+dh);
        return int(y.size()-1);
     };
     b1=add(2048,1./16); b2=add(8192,.25);
     b3=add(32768,1.); b4=add(131072,2.);
     b5=add(524288,4.);b6=add(2097152,8.);
     b7=add(2*D+2048,32.);
    }
    int locate(double t){
        if(t<0)return 0;
        if(t<2048)return int(t*16);
        if(t<8192)return b1+int((t-2048)*4);
        if(t<32768)return b2+int(t-8192);
        if(t<131072)return b3+int((t-32768)/2);
        if(t<524288)return b4+int((t-131072)/4);
        if(t<2097152)return b5+int((t-524288)/8);
        return min(b7-1,b6+int((t-2097152)/32));
    }
};
int main(int argc,char** argv){
 if(argc>1)x=atof(argv[1]);
 if(argc>2)dx=atof(argv[2]);
 if(argc>3)P=atof(argv[3]);
 if(argc>4)D=atof(argv[4]);
 if(argc>5)C=atof(argv[5]);
 if(argc>6)s=atof(argv[6]);
 if(argc>7)u=atof(argv[7]);
 if(argc>8)t=atof(argv[8]);
 if(argc>9)kbeta=atof(argv[9]);
 if(argc>10)A=atof(argv[10]);
 if(argc>11)k=atof(argv[11]);
 H hist(D);int n=hist.y.size()-1;
 vector<double> lo(n+1),hi(n+1),sup(n+1);
 int ct=0;
 for(int i=-int(sqrt(D)+5);i<=int(sqrt(D)+5);i++) if(i){
    int s0=int(s)*((i<0)?-1:1);
    for(int j=s0*(abs(i)+1);;j+=s0*2){
        auto f=[&](double z){return s*(2*k+2*(z-i)*(z-j));};
        double a=f(x-dx),b=f(x+dx);
        if(a>b)swap(a,b);
        if(a>2*D)break;
        if(b>P-16){
            double w=2*A/pi/abs(i-j);
            lo[hist.locate(a-1.e-7)+1]+=w;
            hi[hist.locate(b+1.e-7)+1]+=w;ct++;
        }
    }
 }
 for(int i=1;i<=n;i++){lo[i]+=lo[i-1];hi[i]+=hi[i-1];}
 auto mass=[&](double a,double b){return max(0.,lo[hist.locate(b)+1]-hi[max(0,hist.locate(a)-1)]);};
 struct R{double a,b,v;};
 vector<R> phi;
 if(kbeta>2){
    phi={{-6,8,1.}};
 }else if(kbeta==2){
    phi={{-1,1,1.},{-3,4,.5},{-6,8,.22}};
 }else if(kbeta==1){
    phi={{-.7,.7,1.},{-2.1,2.5,.4},{-6,8,.18}};
 }else if(kbeta==0){
    phi={{-.42,.62,1.},{-.75,1,.44},{-1.2,2.5,.32},{-2,4,.15},{-6,8,.12}};
 }else{
    phi={{-.5,.5,1.},{-1,1,.4},{-3,3.9,.18},{-6,8,.12}};
 }
 for(double yy=8;yy<P;yy*=2)phi.push_back({-6,2*yy,1.5/yy});
 for(double yy=P;yy<2*D;yy*=2)phi.push_back({phi.back().a,2*yy,C/yy});
 auto tail=[&](double Y){return ((s>0?2.:.25)/sqrt(Y));};
 double base=C*tail(2*D)*2;
 double worst=0;
 for(int i=hist.locate(P);hist.y[i]<D;i++){
    double a=hist.y[i],b=hist.y[i+1];
    double g=base;
    for(int j=0;j<(int)phi.size();j++){
        auto r=phi[j];
        double dv=max(0.,r.v-(j+1<(int)phi.size()?phi[j+1].v:0.));
        g+=dv*mass(a+r.a,b+r.b);
    }
    sup[i]=m(a)*g*1.005;
    worst=max(worst,sup[i]*b);
 }
 cout<<"H rows="<<ct<<" worst="<<worst<<" x,dx="<<x<<","<<dx<<" P="<<P<<" D="<<D<<" Tbase="<<base<<endl;
 vector<vector<double>> M;
 int n0=hist.locate(D);
 M.push_back(sup);
 for(int l=1;(1<<l)<n;l++){
    M.emplace_back(n+1);
    for(int i=0;i+(1<<l)<=n;i++)M[l][i]=max(M[l-1][i],M[l-1][i+(1<<(l-1))]);
 }
 auto query=[&](double a,double b){
     int i=hist.locate(a),j=hist.locate(b)+1;
     int l=__lg(j-i+1);
     return max(M[l][i],M[l][j+1-(1<<l)]);
 };
 for(double delta : {0.,.2,.3,.5,1.,2.,5.,10.,25.,50.,100.,P/2.,P}){
    double T=0,Ta=0;
    for(int i=-int(sqrt(D)+5);i<=int(sqrt(D)+5);i++) if(i){
       int s0=int(s)*((i<0)?-1:1);
       for(int j=s0*(abs(i)+1);;j+=s0*2){
         auto f=[&](double z){return s*(2*k+2*(z-i)*(z-j));};
         double a=f(x-dx),b=f(x+dx);
         if(a>b)swap(a,b);
         if(a>D+delta)break;
         if(b>=P-delta){
            double w=2*A/pi/abs(i-j);
            double v=query(max(P,a-delta),min(D,b+delta));
            T+=w*v;
            Ta+=w/a;
         }
       }
    }
    cout<<delta<<"/"<<T<<"+"<<C*tail(D)*1.01<<"="<<T+C*tail(D)*1.01<<" (mean "<<T/Ta<<")"<<endl;
 }
}

