// Tangent of the residue solution w.r.t. each log modulus and phase.
// This separate object imports the sweep for the helper routines and speeds
// up the numerical minimization. The actual launch uses field.cpp independently.
#include "field.cpp"
struct Tangent: Sweep {
    using Sweep::Sweep;
    vector<int> piv;
    vector<cd> dual;
    cd jac(double x, cd* out) {
        int k=active.size();
        if(!k)return 0.;
        cc.resize(k);uv.resize(k);rhs.resize(k);B.resize(k*k);A.resize(k*k);
        for(int a=0;a<k;a++){
            int i=active[a].i;
            double l=-s[i]*mm[i],p=constphase[i]-2*(LD)z[i].real()*x;
            cc[a]=rhs[a]=cd(-std::sin(p),-std::cos(p))*(eta[i]*std::exp(l));
            uv[a]=cd(z[i].real(),s[i]*z[i].imag());
        }
        for(int a=0;a<k;a++)for(int b=0;b<k;b++){
            cd w=uv[a]-std::conj(uv[b]);
            B[a*k+b]=cc[a]*std::conj(w)/std::norm(w);
        }
        // Solve L b = c and v' L = 1' by the same pivoted LU.
        piv.resize(k);dual.assign(k,1.);
        for(int a=0;a<k;a++){
            cd *ar=&A[a*k];
            std::fill(ar,ar+k,cd(0.));ar[a]=1.;
            for(int j=0;j<k;j++){
                cd v=B[a*k+j];
                for(int b=0;b<k;b++)ar[b]+=v*std::conj(B[j*k+b]);
            }
        }
        for(int a=0;a<k;a++){
            int p=a;double mx=std::norm(A[a*k+a]);
            for(int b=a+1;b<k;b++){
                double v=std::norm(A[b*k+a]);
                if(v>mx){mx=v;p=b;}
            }
            piv[a]=p;
            if(a!=p){
                for(int j=0;j<k;j++)std::swap(A[a*k+j],A[p*k+j]);
                std::swap(rhs[a],rhs[p]);
            }
            cd inv=std::conj(A[a*k+a])/mx;
            A[a*k+a]=inv;
            for(int b=a+1;b<k;b++){
                cd v=(A[b*k+a]*=inv);
                for(int j=a+1;j<k;j++)A[b*k+j]-=v*A[a*k+j];
                rhs[b]-=v*rhs[a];
            }
            // Transpose of upper triangle. Later swaps affect only later rows.
            cd v=(dual[a]*=inv);
            for(int j=a+1;j<k;j++)dual[j]-=v*A[a*k+j];
        }
        cd sum=0;
        for(int a=k-1;a>=0;a--){
            cd v=rhs[a],u=dual[a];
            for(int j=a+1;j<k;j++){
                v-=A[a*k+j]*rhs[j];u-=A[j*k+a]*dual[j];
            }
            sum+=(rhs[a]=v*A[a*k+a]);
            dual[a]=u;
        }
        for(int a=k-1;a>=0;a--)std::swap(dual[a],dual[piv[a]]);
        for(int i=0;i<k;i++){
            cd ca=0,t=0.;
            for(int j=0;j<k;j++){
                ca-=std::conj(B[i*k+j])*rhs[j];
                t+=dual[j]*B[j*k+i];
            }
            cd u=std::conj(dual[i]*rhs[i]),v=std::conj(t*ca);
            int j=active[i].i;
            out[j]=cd(0.,-2*s[j])*(u+v);
            out[n+j]=-2.*(u-v);
        }
        return -cd(0.,2)*std::conj(sum);
    }
};
extern "C" int band_grad(int n,const cd* z,const cd* zet,const double* y,int m,
                        const double* x,double cutoff,cd* q,cd* J) {
    Tangent sw(n,z,zet,y,0.,-1);
    std::fill(J,J+size_t(m)*2*n,cd(0.));
    for(int j=0;j<m;j++){
        if(!sw.select(x[j],cutoff))return j+1;
        q[j]=sw.jac(x[j],J+size_t(j)*2*n);
        if(!std::isfinite(q[j].real())||!std::isfinite(q[j].imag()))return -j-1;
    }
    return 0;
}
