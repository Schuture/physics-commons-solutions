// S-wave crossed diagram. Factorization for speed only. All momentum and
// frequency dependence is retained, with a direct summation check below.
#pragma once
namespace box {
constexpr int H=8;                // Lagrange interpolation order in log |omega_2|
constexpr double delta=.16;
constexpr double tol=2.e-7;       // absolute leg error in units of bare*L
constexpr int maxrank=64;
struct Rule {
    int n;
    Vec c,s,w;
    explicit Rule(int nc):n(nc+1),c(n),s(n),w(n){
        // GL in theta puts nodes close to both ends in c=cos(theta).
        Vec x,v; gauss_legendre(nc,x,v);
        for(int i=0;i<nc;i++){
            double t=PI*(1+x[i])/2;
            c[i]=std::cos(t); s[i]=std::sin(t); w[i]=PI*v[i]*s[i]/4;
        }
        c[nc]=1; // product-integration correction on the forward ray
    }
};
// Stable Lindhard for the forward region. Combine the two arctangents,
// use log1p and a Laurent expansion at large u to avoid catastrophic loss.
static double chi(double q,double nu) {
    double x=q/2,u=abs(nu)/(2*q);
    if (nu==0.) {
        if (abs(x-1)<1e-14) return .5;
        return .5+(1-x*x)/(4*x)*std::log1p(2*std::min(x,1.)/abs(1-x));
    }
    double a=x*x,b=u*u;
    if(u>100*std::max(1.,x)){
        double y=1/b;
        return y*(1./3-y*(a/3+.2-y*(a*a/3+2*a/3+1./7)));
    }
    return .5+(1-a+b)/(8*x)*std::log1p(4*x/((x-1)*(x-1)+b))
           -.5*u*std::atan2(2*u,b+a-1);
}
struct Leg {
    int rank=0,n=0,nnu=0;
    Vec basis;                 // [rank,n]
    vector<Batch> coef;        // [nnu,rank] with all densities
    vector<Batch> exact;       // [nnu,n] optional direct comparison
    double residual=0;
    Leg(const Rule& R,double k,double p,const Vec &nu,bool keep=false,bool direct_only=false) {
        n=R.n;nnu=nu.size();
        vector<Batch> m(nnu*n);
        const double L=logmoment(k,p);
        double Lrem=L;
        for(int i=0;i<n;i++){
            double q2=(k-p)*(k-p)+2*k*p*(1-R.c[i]);
            double weight=(i+1==n?Lrem:R.w[i]/q2);
            Lrem-=weight;
            for(int b=0;b<nnu;b++){
                double t=nu[b]*nu[b];
                double scale= i+1==n ? 4*TF/3 : TF*chi(sqrt(q2),nu[b])/q2;
                for(int d=0;d<D;d++) m[b*n+i][d]=weight*(i+1==n?
                    t/(t+scale*radii[d]):1/(1+scale*radii[d]));
            }
        }
        if(keep)exact=m;
        if(direct_only)return;
        // Pivoted, modified Gram-Schmidt on the actual tabulated angular
        // weight vectors. Projection commutes with linear frequency lookup.
        Vec v(n);
        vector<Batch> a;
        for(;;){
            int pivot=0;
            double err=0;
            for(int b=0;b<nnu;b++){
                Batch sizes{};
                for(int i=0;i<n;i++) for(int d=0;d<D;d++) sizes[d]+=m[b*n+i][d]*m[b*n+i][d];
                for(int d=0;d<D;d++) if(sizes[d]>err){err=sizes[d];pivot=b*D+d;}
            }
            residual=sqrt(err)/L;
            if(residual<tol || rank==n) break;
            if(rank>=maxrank)throw std::runtime_error("increase maxrank");
            for(int i=0;i<n;i++) v[i]=m[(pivot/D)*n+i][pivot%D]/sqrt(err);
            basis.insert(basis.end(),v.begin(),v.end());
            for(int b=0;b<nnu;b++) {
                Batch dot{};
                for(int i=0;i<n;i++) for(int d=0;d<D;d++) dot[d]+=m[b*n+i][d]*v[i];
                for(int i=0;i<n;i++) for(int d=0;d<D;d++) m[b*n+i][d]-=dot[d]*v[i];
                a.push_back(dot);
            }
            rank++;
        }
        coef.resize(nnu*rank);
        for(int b=0;b<nnu;b++)for(int j=0;j<rank;j++)coef[b*rank+j]=a[j*nnu+b];
    }
    inline void interpolate(NKey key,Batch* out,bool direct=false) const {
        int r=direct?n:rank;
        const Batch* __restrict m=(direct?exact:coef).data()+key.inu*r;
        for(int a=0;a<r;a++)for(int d=0;d<D;d++)
            out[a][d]=m[a][d]+key.fn*(m[a+r][d]-m[a][d]);
    }
};
struct Term {
    NKey v1,v2;
    double f,y,weight;
    int offset;
    double lag[H];
};
struct Pair {
    int iw,jw,sign;
    vector<Term> t;
};
struct Library {
    vector<Pair> pairs;
    Vec y;
    int count=0;
    explicit Library(const Setup &S) {
        const auto& g=S.g;
        Vec m,wm;
        double lo=1e6,hi=-1e6;
        for(int iw=0;iw<S.nw;iw++)for(int jw=iw;jw<S.nw;jw++)for(int sign:{1,-1}){
            const double w=g.w[iw],wp=sign*g.w[jw],sum=w+wp;
            S.internal(sum,w,m,wm);
            Pair P{iw,jw,sign,{}};
            for(size_t i=0;i<m.size();i++){
                Term t{};
                t.f=m[i]; t.y=m[i]-sum; t.weight=-.5*wm[i]; // even-frequency average
                if(abs(t.y)<1.e-14)throw std::runtime_error("zero frequency");
                t.v1=S.table[0].make_nkey(w-m[i]); t.v2=S.table[0].make_nkey(m[i]-wp);
                P.t.push_back(t);
                double val=std::log(abs(t.y));
                lo=std::min(lo,val); hi=std::max(hi,val);
                count++;
            }
            pairs.push_back(P);
        }
        lo-=delta*(H/2);
        int n=H+1+int(std::ceil((hi-lo)/delta));
        for(int i=0;i<n;i++) y.push_back(std::exp(lo+delta*i));
        for(auto &P:pairs) for(auto &t:P.t){
            double x=(std::log(abs(t.y))-lo)/delta;
            t.offset=int(x)-H/2+1;
            if(t.offset<0 || t.offset+H>n) throw std::runtime_error("log grid out of range");
            double z=x-t.offset;
            for(int i=0;i<H;i++){
                double s=1.;
                for(int j=0;j<H;j++) if(j!=i)s*=(z-j)/(i-j);
                t.lag[i]=s;
            }
        }
    }
};
struct Geometry {
    int n;
    Vec x,b2;
    Geometry(const Rule& R,double k,double kp,double p,double mu):
        n(R.n),x(n*n),b2(n*n) {
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            const double h=2*k*kp*R.s[i]*R.s[j];
            x[i*n+j]=mu-(p*p+k*k+kp*kp)+2*p*(k*R.c[i]+kp*R.c[j])-2*k*kp*R.c[i]*R.c[j];
            b2[i*n+j]=h*h;
        }
    }
    // y>0. Choose sqrt with positive imaginary part (continuation from B=0).
    void eval(double y,double *re,double *im) const {
        for(int a=0;a<n*n;a++){
            double t=x[a]*x[a]-y*y-b2[a],z=x[a]*y;
            double m=sqrt(t*t+4*z*z),u=sqrt(.5*(m+abs(t))),v=z/u;
            re[a]=(t>0?std::copysign(u,x[a]):v)/m;
            im[a]=-(t>0?abs(v):u)/m;
        }
    }
};
// Apply both leg bases. Geometry depends on the frequencies only through y.
static void project(const Vec &z,const Leg &A,const Leg &B,double *out,Vec& tmp){
    const int n=A.n;
    for(int i=0;i<A.rank;i++){
        std::fill(tmp.begin(),tmp.end(),0.);
        for(int k=0;k<n;k++){
            double c=A.basis[i*n+k];
            for(int j=0;j<n;j++) tmp[j]+=c*z[k*n+j];
        }
        for(int j=0;j<B.rank;j++) {
            double v=0;
            for(int k=0;k<n;k++)v+=tmp[k]*B.basis[j*n+k];
            out[i*B.rank+j]=v;
        }
    }
}
struct Transfer {
    int area;
    Vec re,im;
    Transfer(const Geometry& geom,const Leg &A,const Leg &B,const Vec& y):
          area(A.rank*B.rank),re(y.size()*area),im(y.size()*area){
        Vec xr(geom.n*geom.n),xi(xr.size()),tmp(geom.n);
        for(size_t i=0;i<y.size();i++){
            geom.eval(y[i],xr.data(),xi.data());
            project(xr,A,B,re.data()+i*area,tmp);project(xi,A,B,im.data()+i*area,tmp);
        }
    }
    inline void eval(const Term &t,double gr,double gi,double *__restrict v) const{
        const double *__restrict r=re.data()+t.offset*area,* __restrict s=im.data()+t.offset*area;
        std::fill(v,v+area,0.);
        for(int h=0;h<H;h++){
            double a=t.lag[h]*gr,b=t.lag[h]*gi;
            for(int c=0;c<area;c++) v[c]+=a*r[c]+b*s[c];
            r+=area;s+=area;
        }
    }
};
inline void contract(const double* __restrict v,int ra,int rb,
                     const Batch* __restrict u,const Batch* __restrict w,Batch& sum){
    for(int a=0;a<ra;a++){
        Batch z{};
        for(int b=0;b<rb;b++) for(int d=0;d<D;d++) z[d]+=v[a*rb+b]*w[b][d];
        for(int d=0;d<D;d++) sum[d]+=u[a][d]*z[d];
    }
}
static void radial(const Setup &S,int nr,Vec &ps,Vec &ws,double extra=0.) {
    const auto& g=S.g;
    Vec cuts=g.k; cuts.insert(cuts.end(),{0.,std::sqrt(S.p.mu),S.p.p_max});
    if(extra>0.)cuts.push_back(extra);
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    // No p=k nodes. Smoothstep at both ends of each radial panel, Jacobian
    // 6u(1-u), integrates the logarithmic and squared logarithmic peaks.
    Vec x,wx;
    gauss_legendre(nr,x,wx);
    for(size_t i=1;i<cuts.size();i++)for(int a=0;a<nr;a++){
        double u=(1+x[a])/2,h=cuts[i]-cuts[i-1];
        ps.push_back(cuts[i-1]+h*u*u*(3-2*u));
        ws.push_back(3*wx[a]*h*u*(1-u));
    }
}

static void compute(const Setup& S,int nc,int nr,std::ostream& f,int stop) {
    const auto& g=S.g;
    const int nk=S.nk,N=S.N;
    const Rule rule(nc);
    const Library lib(S);
    Vec ps,ws; radial(S,nr,ps,ws);
    std::cerr<<lib.count<<" internal terms, "<<lib.y.size()<<" interpolation nodes, "
             <<ps.size()<<" radii, "<<nc<<" angles + endpoint\n";
    vector<Batch> matrix(N*N),direct(N*N);
    int maxr=0;double maxerr=0,avg=0;
    const int nt=std::max(rule.n,maxrank);
    vector<Batch> u(nt),v(nt),s(nt),t(nt);
    Vec z(nt*nt),zr(z.size()),zi(z.size());
    const int near=int(std::min_element(g.k.begin(),g.k.end(),[](double a,double b){
        return abs(a-1.)<abs(b-1.);})-g.k.begin());
    for(size_t ip=0;ip<ps.size();ip++) {
        double p=ps[ip],pref=ws[ip]*p*p/(2*PI*PI),xi=S.p.mu-p*p;
        vector<Leg> legs;
        for(int i=0;i<nk;i++){
            legs.emplace_back(rule,g.k[i],p,S.table[0].nug,true);
            const Leg& A=legs.back();maxerr=std::max(maxerr,A.residual);
            maxr=std::max(maxr,A.rank);avg+=A.rank;
        }
        for(int i=0;i<nk;i++)for(int j=i;j<nk;j++) {
            const Leg &A=legs[i],&B=legs[j];
            Geometry geom(rule,g.k[i],g.k[j],p,S.p.mu);
            Transfer tr(geom,A,B,lib.y);
            auto add=[&](vector<Batch>& data,const Pair& pair,const Batch& ab,const Batch& ba){
                const int a=pair.iw*nk+i,b=pair.jw*nk+j,c=pair.iw*nk+j,e=pair.jw*nk+i;
                for(int d=0;d<D;d++){
                    double k=pref*BARE*BARE*radii[d]*radii[d];
                    data[a*N+b][d]+=k*ab[d];
                    data[b*N+a][d]=data[a*N+b][d];
                    if(i!=j && pair.iw!=pair.jw){
                        data[c*N+e][d]+=k*ba[d];
                        data[e*N+c][d]=data[c*N+e][d];
                    }
                }
            };
            for(const auto& pair:lib.pairs){
                const bool both=(i!=j&&pair.iw!=pair.jw);
                // Keep direct comparisons at low frequency and for a widely
                // separated pair, with and without exchanging the momenta.
                const bool check=(i==near && (j==near || j==near+1) &&
                    (pair.iw==0 || pair.iw==2) &&
                    (pair.jw==0 || pair.jw==3 || pair.jw==S.nw-1));
                Batch ab{},ba{},dab{},dba{};
                for(const auto& term:pair.t){
                    double fac=term.weight/(xi*xi+term.f*term.f);
                    double gr=fac*xi,gi=fac*term.f*(term.y>0?1:-1);
                    tr.eval(term,gr,gi,z.data());
                    A.interpolate(term.v1,u.data());B.interpolate(term.v2,v.data());
                    contract(z.data(),A.rank,B.rank,u.data(),v.data(),ab);
                    if(both){
                        A.interpolate(term.v2,s.data());B.interpolate(term.v1,t.data());
                        contract(z.data(),A.rank,B.rank,s.data(),t.data(),ba);
                    }
                    if(check) {
                        geom.eval(abs(term.y),zr.data(),zi.data());
                        for(int a=0;a<rule.n*rule.n;a++)z[a]=gr*zr[a]+gi*zi[a];
                        A.interpolate(term.v1,u.data(),true);B.interpolate(term.v2,v.data(),true);
                        contract(z.data(),rule.n,rule.n,u.data(),v.data(),dab);
                        if(both){
                            A.interpolate(term.v2,s.data(),true);B.interpolate(term.v1,t.data(),true);
                            contract(z.data(),rule.n,rule.n,s.data(),t.data(),dba);
                        }
                    }
                }
                add(matrix,pair,ab,ba);
                if(check)add(direct,pair,dab,dba);
            }
        }
        if((ip+1)%nr==0 || ip==0) S.progress(ip+1,ps.size());
        if(stop>0 && int(ip)+1>=stop)break;
    }
    std::cerr<<"max leg residual/L "<<maxerr<<" max rank "<<maxr<<" mean rank "
             <<avg/(ps.size()*nk)<<"\n";
    for(int d=0;d<D;d++){
        Vec vals(matrix.size());
        for(size_t i=0;i<matrix.size();i++)vals[i]=matrix[i][d];
        writev(f,vals);
        for(size_t i=0;i<direct.size();i++)vals[i]=direct[i][d];
        writev(f,vals);
    }
}
}  // namespace box
static void crossed(const Setup& S,std::ostream& f,int n,int np,int stop) {
    box::compute(S,n,np,f,stop);
}
