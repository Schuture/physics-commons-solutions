#include "preparation.hpp"
#include <chrono>
using namespace g2d;
// Optional separate, deterministic MC pass. Arguments are read one job per line.
int main(){
    std::string model,path;int N,seed,eq;double Tp,rho;
    while(std::cin>>model>>N>>Tp>>eq>>seed>>rho>>path){
        auto start=std::chrono::steady_clock::now();
        Sample g(N,Param(model,rho));MC(g,seed).prepare(Tp,eq);g.save(path);
        double t=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<model<<" "<<N<<" "<<Tp<<" "<<seed<<" "<<g.mc_energy<<" "<<g.acc<<" "<<g.swacc<<" "<<g.mc_err<<" "<<t<<std::endl;
    }
}
