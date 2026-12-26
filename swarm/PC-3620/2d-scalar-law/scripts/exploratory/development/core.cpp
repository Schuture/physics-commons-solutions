#include <bits/stdc++.h>
using namespace std;
using F=double;
const double pi=acos(-1.);
double A=.30,k=.258,x=.5,dx=0,P=100,s=1.,u=.1799,t=.36,h=.005,T=.006;
int it=40,spac=1;
double m(double d){
 double r=t/(1+t);
 return max(0.,(d+(1+1/t)*A*A/u-u*(1-r/4))/(d*d-d*u+A*A/t+r*u*u/4));
}
struct Pool{
 vector<double> h;
 vector<vector<double>> maxv;
 Pool(){}
 void build(const vector<double> &f){
     int n=f.size();
     maxv.resize(1+__lg(n));
     maxv[0]=f;
     for(int l=1;l<(int)maxv.size();l++){
         int shift=1<<(l-1);
         maxv[l].resize(n);
         for(int i=0;i+2*shift<=n;i++)
             maxv[l][i]=max(maxv[l-1][i],maxv[l-1][i+shift]);
     }
 }
 double query(int i,int j){
    int l=__lg(j+1-i);
    return max(maxv[l][i],maxv[l][j+1-(1<<l)]);
 }
};
struct Edge{int i,j;double w;};
struct C{double a,b,w;};
vector<C> centers(double P){
 vector<C> c;
 int K=int(sqrt(P)+10);
 for(int i=-K;i<=K;i++) if(i)
   for(int j=-int(3*P+10);j<=int(3*P+10);j++) if(abs(j)>abs(i)&&abs(j-i)%2){
      auto f=[&](double a){return s*(2*k+2*(a-i)*(a-j));};
      double a=f(x-dx),b=f(x+dx);
      if(a>b)swap(a,b);
      if(a<=2*P+1.e-6 && b>=-20)
       c.push_back({a-1.e-7,b+1.e-7,2*A/pi/abs(i-j)});
   }
 return c;
}
int main(int argc,char** argv){
 if(argc>1)x=atof(argv[1]);
 if(argc>2)dx=atof(argv[2]);
 if(argc>3)P=atof(argv[3]);
 if(argc>4)h=atof(argv[4]);
 if(argc>5)T=atof(argv[5]);
 if(argc>6)s=atof(argv[6]);
 if(argc>7)u=atof(argv[7]);
 if(argc>8)t=atof(argv[8]);
 if(argc>9)it=atoi(argv[9]);
 if(argc>10)spac=atoi(argv[10]);
 if(argc>11)A=atof(argv[11]);
 if(argc>12)k=atof(argv[12]);
 vector<double> Y;
 double Z=(1+1/t)*A*A/u-u*(1-t/(1+t)/4);
 double yy=-Z;
 while(yy<P-1.e-9){
  Y.push_back(yy);
  double di=h;
  if(spac==1)di=h*max(1.,min(200.,abs(yy)*1.2));
  if(spac==2)di=h*max(1.,min(20.,abs(yy)));
  yy+=di;
 }
 int n=Y.size(); Y.push_back(P);
 vector<double> mmax(n),f(n),g(n);
 vector<int> rpt(n+1);vector<Edge> edges;
 auto cs=centers(P);
 for(int i=0;i<n;i++){
    double a=Y[i],b=Y[i+1];
    mmax[i]=f[i]=max(m(a),m(b))+.0001;
    if(a<.3 && b>-.1)mmax[i]=max(mmax[i],m((a+b)/2)+.0001);
    rpt[i]=edges.size();
    for(auto c:cs){
      double l=c.a-b,r=c.b-a;
      if(l>P||r<-Z)continue;
      int l0=max(0,int(lower_bound(Y.begin(),Y.end(),l)-Y.begin())-1);
      int r0=min(n-1,int(upper_bound(Y.begin(),Y.end(),r)-Y.begin())-1);
      if(l0<=r0)edges.push_back({l0,r0,c.w});
    }
 }
 rpt[n]=edges.size();
 Pool pool;
 cout<<"input "<<x<<" "<<dx<<" "<<P<<" "<<h<<" "<<T<<" "<<s<<" "<<u<<" "<<t<<" "<<it<<" "<<spac<<" N="<<n<<" M="<<edges.size()<<endl;
 double mv=*max_element(f.begin(),f.end());
 for(auto &v:f) v/=mv;
 for(int step=0;step<it;step++){
     pool.build(f);
     double top=0,lam=0,loc=0;
     for(int i=0;i<n;i++){
        double acc=T;
        for(int e=rpt[i];e<rpt[i+1];e++){
            auto p=edges[e];
            acc+=p.w*pool.query(p.i,p.j);
        }
        g[i]=mmax[i]*acc;
        if(top<g[i]/f[i])loc=Y[i];
        top=max(top,g[i]/f[i]);lam=max(lam,g[i]);
     }
     if((step+1)%10==0)cout<<step+1<<" "<<lam<<" "<<top<<" "<<loc<<" peak "<<Y[max_element(g.begin(),g.end())-g.begin()]<<endl;
     for(int i=0;i<n;i++)f[i]=.5*(f[i]+g[i]/lam);
 }
 for(double y:{-6.,-3.,-2.,-1.,-.75,-.5,-.3,-.1,0.,.3,.5,.7,1.,1.25,1.5,2.,2.5,3.,4.,6.,8.,12.,16.,24.,32.,64.,128.,256.,512.}){
    double a=0,b=0;
    for(int i=0;i<n;i++)if(Y[i+1]>=y){a=max(a,f[i]);b=max(b,f[i]*Y[i+1]);}
    if(y<P)cout<<y<<" "<<a<<" "<<b<<" | ";
 }
 cout<<endl;
}

