// Optional neighbour lookup for swap MC in the 1024-particle box.
// Each of 64 query bins on each axis holds a bitmap of particles j that
// might be within cutoff for some query position in that bin. For fixed
// sigma_j, sigma_ij increases in sigma_i on the simulated diameter interval
// (its piecewise derivatives are (1 +/- 0.4 sigma_i)/2). Thus a query
// with the maximum diameter suffices even for proposed swaps.
struct SlabList {
    static constexpr int bins=64, words=16;
    double bins_per_length;
    uint64_t candidates[3][bins][words];
    uint64_t current[3][words*64];
    void change(const Params& p, const double* r, double sj, int j) {
        double rad=(p.xc*sigma_ij_fn(p.sig_max,sj,p.nonadd)+1e-8)*bins_per_length;
        for (int a=0;a<3;++a) {
            double x=r[a]*bins_per_length;
            int lo=int(std::floor(x-rad)), hi=int(std::floor(x+rad));
            unsigned shift=unsigned(lo)&63u;
            uint64_t base=(uint64_t(1)<<(hi-lo+1))-1;
            uint64_t mask=(base<<shift)|(base>>((-shift)&63u));
            for (uint64_t diff=mask^current[a][j]; diff; diff &= diff-1)
                candidates[a][__builtin_ctzll(diff)][j>>6] ^= uint64_t(1)<<(j&63);
            current[a][j]=mask;
        }
    }
    void init(const Params& p, const double* pos, const double* sig) {
        bins_per_length=bins/p.L;
        std::memset(candidates,0,sizeof candidates);
        std::memset(current,0,sizeof current);
        for (int j=0;j<p.N;++j) change(p,pos+3*j,sig[j],j);
    }
    double energy_for(const Params& p, const double* pos, const double* sig, int i,
                     double xi, double yi, double zi, double si, int skip) const {
        auto bx=candidates[0][int(xi*bins_per_length)&63];
        auto by=candidates[1][int(yi*bins_per_length)&63];
        auto bz=candidates[2][int(zi*bins_per_length)&63];
        double E=0;
        for(int t=0;t<words;t++) {
            for(uint64_t bits=bx[t]&by[t]&bz[t];bits;bits&=bits-1) {
                int j=64*t+__builtin_ctzll(bits);
                if (i==j || skip==j) continue;
                double dx=pbc_delta(xi-pos[3*j],p.L,p.invL);
                double dy=pbc_delta(yi-pos[3*j+1],p.L,p.invL);
                double dz=pbc_delta(zi-pos[3*j+2],p.L,p.invL);
                double r2=dx*dx+dy*dy+dz*dz;
                double sij=sigma_ij_fn(si,sig[j],p.nonadd);
                E+=pair_energy(r2,sij,p);
            }
        }
        return E;
    }
} slabs;
