// Optional projected shift-invert solver. Include inside struct System.
// Requires CHOLMOD and ARPACK-NG. The dense or Lanczos routes remain available.
void eigs_inverse(const HessianCSR& H, int want, std::vector<double>& evals,
                  std::vector<std::vector<double>>& evecs) const {
    int d = H.D;
    const double shift = 1e-5;
    // H is symmetric, so the full CSR is also a CSC. CHOLMOD uses one triangle.
    cholmod_common com;
    cholmod_start(&com);
    com.nmethods = 1;
    com.method[0].ordering = CHOLMOD_AMD;
    com.supernodal = CHOLMOD_SUPERNODAL;
    cholmod_sparse A{};
    A.nrow = A.ncol = d;
    A.nzmax = H.val.size();
    A.p = const_cast<int*>(H.rowptr.data());
    A.i = const_cast<int*>(H.colind.data());
    A.x = const_cast<double*>(H.val.data());
    A.stype = -1;
    A.itype = CHOLMOD_INT;
    A.xtype = CHOLMOD_REAL;
    A.dtype = CHOLMOD_DOUBLE;
    A.sorted = A.packed = 1;
    cholmod_factor *factor = cholmod_analyze(&A, &com);
    double beta[2] = {shift,0};
    if (!factor || !cholmod_factorize_p(&A,beta,nullptr,0,factor,&com) || factor->minor != (size_t)d) {
        // Indefinite beyond the shift. Never silently lose a negative mode.
        if (factor) cholmod_free_factor(&factor,&com);
        cholmod_finish(&com);
        eigs_dense(H,want+3,evals,evecs);
        if (evals.front() >= -1.e-9) throw std::runtime_error("shifted factorization failed");
        return;
    }
    auto project = [d](double* u){
        double mean[3]={};
        for (int i=0;i<d;i+=3)
            for (int a=0;a<3;a++) mean[a]+=u[i+a];
        for (double &v:mean) v /= (d/3);
        for (int i=0;i<d;i+=3)
            for (int a=0;a<3;a++) u[i+a]-=mean[a];
    };
    const int ncv = std::min(d-3,std::max(2*want+1,20));
    const int lworkl = ncv * (ncv+8);
    const double tol = 1e-11;
    std::vector<double> resid(d), V(size_t(d)*ncv), workd(3*d), workl(lworkl);
    int ido=0, info=1, iparam[11]={}, ipntr[11]={};
    iparam[0]=1; iparam[2]=300; iparam[6]=1;
    std::mt19937_64 rng(1234567);
    std::normal_distribution<double> norm(0,1);
    for(double& elem:resid) elem=norm(rng);
    project(resid.data());
    cholmod_dense *rhs=cholmod_allocate_dense(d,1,d,CHOLMOD_REAL,&com);
    cholmod_dense *out=nullptr, *y=nullptr, *e=nullptr;
    while (true) {
        dsaupd_c(&ido,"I",d,"LA",want,tol,resid.data(),ncv,V.data(),d,iparam,ipntr,
                 workd.data(),workl.data(),lworkl,&info);
        if(ido==99) break;
        if(ido!=-1 && ido!=1) throw std::runtime_error("unexpected ARPACK operation");
        double *x=(double*)rhs->x;
        std::copy_n(workd.data()+ipntr[0]-1,d,x);
        project(x);
        if(!cholmod_solve2(CHOLMOD_A,factor,rhs,nullptr,&out,nullptr,&y,&e,&com))
            throw std::runtime_error("CHOLMOD solve failed");
        double *z=workd.data()+ipntr[1]-1;
        std::copy_n((double*)out->x,d,z);
        project(z);
    }
    cholmod_free_dense(&rhs,&com);
    cholmod_free_dense(&out,&com);
    cholmod_free_dense(&y,&com);
    cholmod_free_dense(&e,&com);
    cholmod_free_factor(&factor,&com);
    cholmod_finish(&com);
    if (info!=0 || iparam[4]!=want) throw std::runtime_error("ARPACK iteration failed");
    std::vector<int> select(ncv);
    std::vector<double> mu(want), modes(size_t(d)*want);
    dseupd_c(1,"A",select.data(),mu.data(),modes.data(),d,0.0,"I",d,"LA",want,
             tol,resid.data(),ncv,V.data(),d,iparam,ipntr,workd.data(),workl.data(),lworkl,&info);
    if (info!=0) throw std::runtime_error("ARPACK extraction failed");
    evals.resize(want);
    evecs.assign(want,std::vector<double>(d));
    std::vector<double> w(d);
    for(int k=0;k<want;k++) {
        const int j=want-1-k;
        evals[k]=1.0/mu[j]-shift;
        std::copy_n(modes.data()+size_t(d)*j,d,evecs[k].data());
        matvec(H,evecs[k].data(),w.data());
        double r2=0;
        for (int t=0;t<d;t++) {
            double r=w[t]-evals[k]*evecs[k][t];
            r2+=r*r;
        }
        if (!(std::sqrt(r2)<1.e-7) || (k && evals[k]<evals[k-1]))
            throw std::runtime_error("Ritz residual or ordering failed");
    }
}
