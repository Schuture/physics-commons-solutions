// Direct low-frequency check of the actual production box quadrature.
// No leg compression or interpolation of the azimuthal propagator here.
#define PLASMON_TEST_DRIVER
#include "revised.cpp"
static void point(Setup& S,int nc,int nr,double k,int mode){
    Vec p,wp;
    box::radial(S,nr,p,wp,k);
    box::Rule R(nc);
    const int dim=R.n*R.n;
    const double w=S.g.w.front();
    const Params& P=S.p;
    Batch plus{},minus{};
    vector<Batch> leg1(R.n),leg2(R.n);
    Vec re(dim),im(dim),h(dim),m,wm;
    for(size_t ip=0;ip<p.size();ip++){
        const double pref=wp[ip]*p[ip]*p[ip]/(2*PI*PI),xi=P.mu-p[ip]*p[ip];
        box::Leg A(R,k,p[ip],S.table[0].nug,true,true);
        box::Geometry geom(R,k,k,p[ip],P.mu);
        for(int sign:{1,-1}){
            double y0=w+sign*w;
            build_internal_m_grid(P.T,P.wm_max,P.n_m,P.m_grow,P.n_m0,mode==2,y0,w,
                                  m,wm,S.g.gx_m,S.g.gw_m);
            Batch part{};
            for(size_t l=0;l<m.size();l++){
                const double y=m[l]-y0;
                double fac=-wm[l]/(xi*xi+m[l]*m[l]);
                geom.eval(abs(y),re.data(),im.data());
                for(int a=0;a<dim;a++)h[a]=fac*(xi*re[a]+m[l]*(y>0?im[a]:-im[a]));
                A.interpolate(S.table[0].make_nkey(w-m[l]),leg1.data(),true);
                A.interpolate(S.table[0].make_nkey(m[l]-sign*w),leg2.data(),true);
                box::contract(h.data(),R.n,R.n,leg1.data(),leg2.data(),part);
            }
            for(int d=0;d<D;d++)
                (sign>0?plus:minus)[d]+=pref*BARE*BARE*radii[d]*radii[d]*part[d];
        }
    }
    std::cout<<std::setprecision(12)<<k<<" "<<nc<<" "<<nr<<" "<<p.size()<<" "<<mode<<" "
             <<P.wm_max<<" "<<plus[5]<<" "<<plus[7]<<" "<<minus[5]<<" "<<minus[7]<<" "
             <<.5*(plus[5]+minus[5])<<" "<<.5*(plus[7]+minus[7])<<"\n"<<std::flush;
}
// Exact input settings described for the two earlier plots, evaluated using
// the *code* of the old driver. Counts need not match a historical caption.
static void legacy_cuts(){
    std::cout<<"# rs nk nc np nl nm kstar V1 Vcr\n";
    for(int ref:{2,6})for(int nc:{4,5,8,12,24,48,96,192}){
        Params p; p.T=.01;p.mu=solve_mu_T(p.T);p.w_max=30;p.rs=ref;
        p.k_compact=ref==2?0:1;p.n_lseg=ref==2?5:4;p.n_c=nc;
        p.n_m=ref==2?4:3;p.n_m0=ref==2?4:1;p.m_grow=ref==2?2.8:5.5;
        WTable wt;wt.build(p);
        Grids g;build_grids(p,g,wt);
        double k=0.;
        for(auto a:g.k)if(abs(a-sqrt(p.mu))<abs(k-sqrt(p.mu)))k=a;
        const double w=g.w[0];
        Vec wm,ww;
        build_internal_m_grid(p.T,p.wm_max,p.n_m,p.m_grow,p.n_m0,0,0,w,
                              wm,ww,g.gx_m,g.gw_m);
        double v1=0,vc=0;
        for(int i=0;i<p.n_c1;i++){
            double q=k*sqrt(2*(1-g.cx1[i]));
            v1+=g.cw1[i]*.25*(wt.eval(q,0.)+wt.eval(q,2*w));
        }
        vector<QKey> qk;
        for(double a:g.p)for(double c:g.cx)
            qk.push_back(wt.make_qkey(sqrt(k*k+a*a-2*k*a*c)));
        for(int s:{1,-1})vc+=.5*vcr_ell_fast(k,w,k,w*s,p,g,wt,{},qk.data(),qk.data());
        std::cout<<std::setprecision(12)<<ref<<" "<<g.k.size()<<" "<<nc<<" "
                 <<g.p.size()<<" "<<g.l.size()<<" "<<wm.size()<<" "<<k<<" "<<v1<<" "<<vc<<"\n";
    }
}
// The six pairs include the maxima, over the base 24 -> 48 sweep, of
// either |Delta V| or |s_i Delta V s_j|. They are matrix indices, not
// radial indices. Check a further angular doubling without acceleration,
// and replace the transfer interpolant by W at the requested frequencies.
static void stress(const Setup& S,int ia,int ib,int nc) {
    const int nk=S.nk;
    const auto& g=S.g;
    const double k=g.k[ia%nk],kp=g.k[ib%nk];
    const double w=g.w[ia/nk],wp=g.w[ib/nk];
    Vec p,dp;
    box::radial(S,4,p,dp);
    const box::Rule R(nc);
    const int n=R.n;
    vector<Batch> a(n),b(n);
    Vec re(n*n),im(n*n),h(n*n),m,wm;
    Batch tab{},raw{};
    for(int sign:{1,-1}){
        S.internal(w+sign*wp,w,m,wm);
        Vec nu1,nu2;
        for(double om:m){
            nu1.push_back(abs(om-w));
            nu2.push_back(abs(om-sign*wp));
        }
        for(size_t i=0;i<p.size();i++){
            const double x=S.p.mu-p[i]*p[i];
            const double pref=-.5*dp[i]*p[i]*p[i]*BARE*BARE/(2*PI*PI);
            box::Geometry geom(R,k,kp,p[i],S.p.mu);
            box::Leg A(R,k,p[i],S.table[0].nug,true,true);
            box::Leg B(R,kp,p[i],S.table[0].nug,true,true);
            box::Leg C(R,k,p[i],nu1,true,true),E(R,kp,p[i],nu2,true,true);
            for(size_t j=0;j<m.size();j++){
                const double y=m[j]-w-sign*wp;
                double fac=pref*wm[j]/(x*x+m[j]*m[j]);
                geom.eval(abs(y),re.data(),im.data());
                for(int l=0;l<n*n;l++)
                    h[l]=fac*(x*re[l]+m[j]*(y>0?im[l]:-im[l]));
                A.interpolate(S.table[0].make_nkey(nu1[j]),a.data(),true);
                B.interpolate(S.table[0].make_nkey(nu2[j]),b.data(),true);
                box::contract(h.data(),n,n,a.data(),b.data(),tab);
                box::contract(h.data(),n,n,C.exact.data()+j*n,E.exact.data()+j*n,raw);
            }
        }
    }
    for(int d=0;d<D;d++){
        const double r=radii[d];
        std::cout<<std::setprecision(13)<<ia<<" "<<ib<<" "<<nc<<" "<<r<<" "
                 <<k<<" "<<kp<<" "<<w<<" "<<wp<<" "<<tab[d]*r*r<<" "<<raw[d]*r*r<<"\n";
    }
    std::cout.flush();
}
int main(int argc,char** argv){
    if(argc==2 && string(argv[1])=="--legacy"){legacy_cuts();return 0;}
    if(argc==2 && string(argv[1])=="--stress"){
        Setup base(12,.01,1,0,0);
        std::cout<<"# i j nc rs k kp w wp Vtab Vdirect\n";
        for(auto ij:vector<std::pair<int,int>>{{0,9},{4,6},{5,5},{88,90},{100,102},{136,138}}){
            for(int nc:{48,96})stress(base,ij.first,ij.second,nc);
        }
        return 0;
    }
    std::cout<<"# k nc nr np loop cutoff plus2 plus6 minus2 minus6 even2 even6\n";
    Setup base(12,.01,1,0,0),fine(12,.01,1,0,1);
    double ks=base.g.k[5];
    for(double k:{ks,1.}){
        for(int nc:{8,12,24,48,72,96})point(base,nc,4,k,0);
        for(int nr:{3,6,8,12})point(base,48,nr,k,0);
        point(fine,48,8,k,1);
        point(fine,48,12,k,1);
        // The near-shell point isolates the effect of swapping compressed
        // frequency panels for the full uniform Matsubara sum.
        if(k==ks)point(fine,24,6,k,2);
    }
}
