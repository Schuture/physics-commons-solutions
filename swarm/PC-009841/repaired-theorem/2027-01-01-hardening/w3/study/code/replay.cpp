// Detached checker for fixed leaves. There is no search, root grid,
// depth or branching strategy here. Use audit.py for coverage.
#include "bounds.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cstdlib>
#include <omp.h>

using namespace w3;
namespace {
double read_exact(std::istream& in) {
    std::string s;
    need(bool(in>>s),"missing dyadic");
    char* end=nullptr;
    const double x=std::strtod(s.c_str(),&end);
    need(end==s.data()+s.size()&&std::isfinite(x),"dyadic syntax");
    std::ostringstream canonical; canonical<<std::hexfloat<<x;
    need(s==canonical.str(),"dyadic failed round trip");
    return x;
}
template<class A>
long long check_line(int g,const std::string& line) {
    int depth;
    std::string mode;
    size_t size;
    Box box;
    std::istringstream in(line);
    need(bool(in>>box.group>>depth>>mode>>size),"header");
    need(box.group==g&&depth>=0&&depth<=22&&size>0&&size<=8000,"group/counts");
    double factor=read_exact(in);
    need(0<factor&&factor<=2,"factor");
    for(int i=0;i<3;++i) {
        double l=read_exact(in),r=read_exact(in);
        need(0<=l&&l<r&&r<=1,"invalid interval");
        box.lo[i]=l;box.hi[i]=r;
    }
    Ball top=Ball::dy(read_exact(in)),second=Ball::dy(read_exact(in));
    std::string extra;
    need(!(in>>extra),"trailing");
    if(g==3) {
        need(top < Ball(-5)/128 && second < Ball(-103)/4096,"recorded partials");
    } else {
        Ball limit=(g==2?-Ball::dy(box.lo[1])/1024:-Ball(1)/131072);
        need(top<limit && top<=second && second<=top,"recorded sign");
    }
    Counter cnt;
    Chart<A> inputs(box);
    inputs.integrate(factor,cnt);
    need(inputs.grid.size()==size,"integration count");
    inputs.spin(box);
    Optical<A> expr(inputs);
    Bound verified;
    if constexpr(corner<A>) verified=critical(expr,cnt);
    else verified=ordinary(expr,cnt);
    need(verified.ok()&&verified.mode==mode,"sign/mode");
    need(verified.upper<=top && verified.other<=second,"claimed upper endpoint");
    return cnt.panels;
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=3 && argc!=4){
        std::cerr<<"usage: replay GROUP leaf_table [line_number]\n";
        return 2;
    }
    const int g=std::stoi(argv[1]);
    const auto selected=argc==4?std::stol(argv[3]):0;
    if(g<0||g>3||selected<0)return 2;
    std::ifstream src(argv[2]);
    std::vector<std::string> lines;
    std::string line;
    while(std::getline(src,line))lines.push_back(line);
    if(!src.eof()||src.bad()||lines.empty()||selected>(long)lines.size())return 2;
    const long first=selected?selected-1:0,end=selected?selected:(long)lines.size();
    std::cout<<backend()<<" group "<<g;
    if(selected)std::cout<<" line "<<selected;
    std::cout<<std::endl;
    long long panels=0,failures=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:panels,failures)
    for(long i=first;i<end;++i) {
        try {
            panels+=g==3?check_line<Dual>(g,lines[i]):check_line<Model>(g,lines[i]);
        }catch(const Refine& r){
            #pragma omp critical(messages)
            {
                std::cerr<<"line "<<i+1<<" failed "<<r.why<<std::endl;
            }
            ++failures;
        }
    }
    if(failures)return 1;
    std::cout<<"PASS "<<end-first<<" bounds, "<<panels<<" panels"<<std::endl;
}
