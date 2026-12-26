// Build with the same floating-point options as gen_aqs (see Makefile).
#define GLASS_TEST
#include "gen_aqs.cpp"
#include <sstream>

static void require(bool ok, const char *msg) {
    if (!ok) throw std::runtime_error(msg);
}

int main() {
    Options o;
    require(!confirmed(.01, .2, o), "rising stress cannot trigger");
    require(!confirmed(-.01, 0., o), "reversible drop counted");
    require(!confirmed(-.004, .2, o), "stress inequality must be strict");
    require(!confirmed(-.01, 1.e-5, o), "return inequality must be strict");
    require(confirmed(-.01, .2, o), "did not count a nonreturning drop");

    o.N=100; o.sweeps=40; o.gamma_max=.002; o.gamma_fixed=.001;
    std::cout<<std::setprecision(15)<<"{\n";
    int idx=0;
    for(std::string name:{"KA2D","KAWCA2D","PIPL2D","HARM2D"}) {
        o.model=name;
        o.Tp=(name=="HARM2D")?.005:((name=="PIPL2D")?.5:.45);
        auto sys=prepare(o,0,1234567+idx);
        // A short trajectory checks the ordinary API and that the fork is isolated.
        auto initial_x=sys.x, initial_y=sys.y;
        std::ostringstream log,snap;
        auto short_run=run_aqs(sys,1,o,log,snap);
        require(sys.x==initial_x && sys.y==initial_y && sys.gamma==0., "initial state mutated");
        require(short_run.d2_fixed.size()==size_t(o.N), "bad shape");
        sys.apply_affine_shear(.071);
        sys.compute_forces();
        double ef=0.,es=0.,ea=0.,eb=0.;
        double h=1.e-6;
        for(int i:{0,8,16,29,37,56,89,99}) for(int dim:{0,1}) {
            auto p=sys, m=sys;
            (dim?p.y:p.x)[i]+=h;
            (dim?m.y:m.x)[i]-=h;
            p.compute_forces();m.compute_forces();
            double f=(m.energy-p.energy)/(2*h);
            ef=std::max(ef,std::abs(f-(dim?sys.fy:sys.fx)[i]));
        }
        auto plus=sys,minus=sys;
        plus.apply_affine_shear(h); minus.apply_affine_shear(-h);
        plus.compute_forces(); minus.compute_forces();
        es=std::abs((plus.energy-minus.energy)/(2*h*sys.L*sys.L)-sys.sxy);

        // Translate particles individually by sheared box vectors, then shear
        // affinely. This exercises vertical wrapping, even for initial gamma != 0.
        auto tilted=sys;
        for(int i=0;i<o.N;++i) {
            tilted.x[i]+=(i%3-1)*sys.L + (i%5-2)*sys.gamma*sys.L;
            tilted.y[i]+=(i%5-2)*sys.L;
        }
        tilted.compute_forces();
        eb=std::abs(tilted.energy-sys.energy);
        for(int i=0;i<o.N;++i)
            eb=std::max(eb,std::hypot(tilted.fx[i]-sys.fx[i],tilted.fy[i]-sys.fy[i]));
        for(double dg:{.001,-.001}) {
            auto p=tilted; p.apply_affine_shear(dg);
            auto d=compute_d2min(sys,sys.x,sys.y,sys.gamma,p.x,p.y,p.gamma,2.5);
            ea=std::max(ea,*std::max_element(d.begin(),d.end()));
        }
        require(ef<3.e-6 && es<1.e-7 && ea<1.e-23 && eb<1.e-8, "engine test failed");
        if(idx++) std::cout<<",\n";
        std::cout<<"  \""<<name<<"\": {\"force_fd\": "<<ef<<", \"stress_fd\": "<<es
                 <<", \"affine_D2\": "<<ea<<", \"image_shift\": "<<eb<<"}";
    }
    std::cout<<"\n}\n";
}
