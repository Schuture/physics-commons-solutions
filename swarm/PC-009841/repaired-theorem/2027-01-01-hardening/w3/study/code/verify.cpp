#include "bounds.hpp"
#include <chrono>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <omp.h>
#include <sstream>
#include <cstring>
#include <cstdlib>

using namespace w3;
namespace {
using Clock=std::chrono::steady_clock;
struct Result {
    Counter work;
    long long visits=0, leaves=0, failed=0, used=0;
    int depth=0;
    double worst=-INFINITY, other=-INFINITY;
    std::string lines;
    void append(const Result& r){
        visits+=r.visits; leaves+=r.leaves; failed+=r.failed;
        used+=r.used;work.panels+=r.work.panels;
        work.prelim+=r.work.prelim;work.kept+=r.work.kept;
        depth=std::max(depth,r.depth);worst=std::max(worst,r.worst);other=std::max(other,r.other);
    }
};
std::vector<Box> roots(int g){
    std::vector<Box> list;
    const double unit=1./16;
    if(g==3){
        for(int i=0;i<32;i++)for(int j=0;j<2;j++)for(int k=0;k<2;k++)
            list.push_back({3,{i/32.,j/128.,k/64.},{(i+1)/32.,(j+1)/128.,(k+1)/64.}});
    }else if(g==0){
        // Cut a small rectangle from the K,s square.
        for(int i=0;i<16;i++)for(int j=-1;j<16;j++)for(int k=0;k<16;k++)
            list.push_back({0,{unit*i,j<0?0:(j==0?1./64:unit*j),unit*k},
                              {unit*(i+1),j<0?1./64:unit*(j+1),j<0&&k==15?63./64:unit*(k+1)}});
    }else if(g==1){
        for(int i=0;i<16;i++)for(int j=0;j<16;j++)for(int k=0;k<16;k++)
            list.push_back({1,{unit*i,j==0?1./64:j*unit,k*unit},
                              {unit*(i+1),unit*(j+1),unit*(k+1)}});
    }else if(g==2){
        for(int j=7;j<=68;j++){
            double h=std::ldexp(1.,-j);
            for(int i=-1;i<16;i++)for(int k=0;k<16;k++)
                list.push_back({2,{i<0?0:(i==0?1./64:i*unit),h,k*unit},
                                  {i<0?1./64:unit*(i+1),2*h,unit*(k+1)}});
        }
    }else throw std::runtime_error("bad group");
    return list;
}
int axis(const Box&b){
    double X=b.width(0),Y=b.width(1),S=b.width(2);
    switch(b.group){
        case 0:
            Y*=b.mid(1)<0.2?1.25:0.68;
            S*=b.mid(2)<0.2?0.70:0.58;
            if(b.mid(0)>0.82 && b.mid(2)<0.25){X*=1.6;S*=1.5;}
            break;
        case 1:
            X*=b.mid(0)<0.16?1.25:1.;
            Y*=0.6+0.1/(b.mid(1)+0.04);
            S*=0.63;
            break;
        case 2:
            if(b.lo[0]==0){
                X*=3.1;
                Y*=0.145/b.mid(1);
                S*=1.0;
            }else{
                Y*=0.6+0.006/b.mid(1);
                S*=0.65;
            }
            break;
        case 3:Y*=4;S*=0.9;break;
    }
    if(X>=Y && X>=S)return 0;
    return Y>=S?1:2;
}
double mesh(const Box&b,int depth){
    double f=1.0;
    if(b.group==3)f=(b.mid(0)<0.1?0.5:0.75);
    if(b.group==0){
        if(b.hi[1]<=.125)f=0.625;
        else if(b.mid(0)<.25)f=0.75;
    }
    if(b.group==1 && b.mid(0)<0.24)f=(b.mid(1)<.15?0.5:0.75);
    if(b.group==2){
        if(b.lo[0]==0)f=0.5;
        else if(b.mid(1)<0.002)f=1.25;
        else f=0.875;
    }
    if(depth>=8) f=std::min(f,0.5);
    if(depth>=12) f=std::min(f,0.3125);
    if(depth>=16) f=std::min(f,0.1875);
    return f;
}
// Stronger than just a sign. The test is performed by Arb.
bool accept(const Bound&r,const Box&b){
    if(!r.ok())return false;
    if(b.group==3)return r.upper<Ball::dy(-0.0390625) && r.other<Ball::dy(-0.025146484375);
    if(b.group==2)return r.upper < -shift(Ball::dy(b.lo[1]),-10);
    return r.upper < -Ball::pow2(-17);
}
template<class A> void visit(const Box&b,int depth,Result&out,std::ostringstream& log){
    if(++out.visits>30000)throw std::runtime_error("root work limit");
    out.depth=std::max(depth,out.depth);
    double factor=mesh(b,depth);
    const char* why="margin";
    double top=INFINITY;
    try{
        Chart<A> c(b);
        c.integrate(factor,out.work); c.spin(b);
        Optical<A> o(c);
        Bound r;
        if constexpr(corner<A>) r=critical(o,out.work); else r=ordinary(o,out.work);
        top=r.upper.updouble();
        if(accept(r,b)){
            double right=r.other.updouble();
            need(top<0 && right<0 && std::isfinite(top)&&std::isfinite(right),"logging");
            need(r.upper<=Ball::dy(top) && r.other<=Ball::dy(right),"outward logging");
            ++out.leaves;out.used+=c.grid.size();
            out.worst=std::max(out.worst,top);
            out.other=std::max(out.other,right);
            log << b.group << ' ' << depth << ' ' << r.mode << ' ' << c.grid.size() << ' ' << factor;
            for(int i=0;i<3;i++)log << ' ' << b.lo[i] << ' ' << b.hi[i];
            log << ' ' << top << ' ' << right << '\n';
            return;
        }
    }catch(const Refine& r){why=r.why;}
    if(depth>=22){
        #pragma omp critical(printlog)
        {
          std::cerr << "unverified group " << b.group << ' ' << why << " upper " << top;
          for(int i=0;i<3;++i)std::cerr << " [" << b.lo[i] << ',' << b.hi[i] << ']';
          std::cerr << '\n';
        }
        ++out.failed;
        return;
    }
    int j=axis(b);
    for(int side=0;side<2;side++)visit<A>(b.child(j,side),depth+1,out,log);
}
} // namespace
int main(int argc,char**argv){
    if(argc!=3 && argc!=5){
        std::cerr<<"verify GROUP output [STRIDE OFFSET]\n";
        return 2;
    }
    int g=std::stoi(argv[1]),stride=1,offset=0;
    if(argc==5){stride=std::stoi(argv[3]);offset=std::stoi(argv[4]);}
    if(stride<=0 || offset<0 || offset>=stride)return 2;
    auto list=roots(g);
    int n=list.size();
    if(offset>=n)return 2;
    std::vector<Result> results(n);
    std::cerr<<backend()<<" prec "<<prec<<" workers "<<omp_get_max_threads()
             <<" group "<<g<<" stride "<<stride<<" offset "<<offset<<std::endl;
    auto start=Clock::now();
    int done=0;
    Result total;
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=offset;i<n;i+=stride){
        std::ostringstream log;log<<std::hexfloat;
        auto& r=results[i];
        if(g==3)visit<Dual>(list[i],0,r,log);else visit<Model>(list[i],0,r,log);
        r.lines=log.str();
        #pragma omp critical(printlog)
        {
            total.append(r);
            ++done;
            if(done%100==0){
                double sec=std::chrono::duration<double>(Clock::now()-start).count();
                std::cerr<<"roots "<<done<<" leaves "<<total.leaves<<" failed "<<total.failed
                         <<" depth "<<total.depth<<" upper "<<total.worst<<" elapsed "<<sec<<std::endl;
            }
        }
    }
    std::ofstream file(argv[2]);
    for(auto& r:results)file<<r.lines;
    file.close();
    if(!file)return 2;
    std::cout<<"group "<<g<<" roots "<<done<<" visits "<<total.visits<<" leaves "<<total.leaves
             <<" failures "<<total.failed<<" depth "<<total.depth<<" panels "<<total.used
             <<" attempted "<<total.work.panels<<" preliminary "<<total.work.prelim
             <<" kept "<<total.work.kept<<" upper "<<std::hexfloat<<total.worst<<" other "<<total.other<<"\n";
    std::cerr<<std::defaultfloat<<"wall_seconds "<<std::chrono::duration<double>(Clock::now()-start).count()<<std::endl;
    if(total.failed||!done||!total.leaves||done!=(n-offset+stride-1)/stride)return 1;
}
