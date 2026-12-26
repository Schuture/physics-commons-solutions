"""Spectral samples for local model. Tangent variable t and shifted height E.
Reduced to 2*denominator period. Uncontrolled cutoff. NOT certified."""
import numpy as np
import scipy.linalg as la
from fractions import Fraction
from numpy import pi

def getmf(t,E,Dmax=8,reps=1,K=30):
    t=Fraction(t)
    r=t.numerator
    s=t.denominator
    N=2*s*reps
    ts=float(t)
    j=np.arange(N)
    v=np.arange(-int(Dmax/4)-2,int(Dmax/4)+3)
    J,M=np.meshgrid(j,v,indexing='ij')
    M=M-(J*r//(2*s))
    S=(-1.)**J
    heights=ts**2+S*(E+2*ts*J+4*M)
    ind=abs(heights)<Dmax
    J,M,S,D=map(lambda k:k[ind],(J,M,S,heights))
    lookup={(n,m):i for i,(n,m) in enumerate(zip(J.tolist(),M.tolist()))}
    uu,vv=np.triu_indices(2*K+1,1)
    uu=uu-K;vv=vv-K
    keep=((vv-uu)%2==1)
    uu=uu[keep];vv=vv[keep]
    b0=(2/np.pi)*(-1.)**((vv-uu-1)//2)/(vv-uu)
    iv=[];jv=[];co=[];pe=[];pv=[];ps=[];bv=[]
    for i,(n,m,sign) in enumerate(zip(J,M,S)):
        j2=n+uu+vv
        m2=m-sign*(uu*vv//2)
        lift=j2//N
        m3=m2+lift*r*reps
        mask=abs(ts**2-sign*(E+2*ts*(j2%N)+4*m3))<Dmax+1.e-9
        for j in np.where(mask)[0]:
            k=lookup.get((j2[j]%N,m3[j]))
            if k is not None:
                iv.append(i);jv.append(k);co.append(b0[j]);pe.append((n+uu[j])%N)
                pv.append((n+vv[j])%N);ps.append(sign);bv.append(lift[j])
    iv,jv,co,pe,pv,ps,bv=map(np.array,(iv,jv,co,pe,pv,ps,bv))
    def make(theta,twist):
        arr=np.zeros((len(D),len(D)),complex)
        np.add.at(arr,(iv,jv),co*np.exp(1j*((theta[pe]+theta[pv])*ps+twist*bv)))
        assert np.max(abs(arr-arr.T.conj()))<1e-8
        return arr
    return N,D,make

def fulltest():
    rng=np.random.default_rng(123)
    for A in [.27,.325,.38]:
        for t in [Fraction(1,d) for d in (40,20,10,6,5,4,3,2)]:
            edges=[-1.,1.]
            for E in np.linspace(.0001,4,11,endpoint=False):
                N,D,make=getmf(t,E,Dmax=12,reps=max(1,10//t.denominator),K=40)
                for run in range(10):
                    if run<4:
                        theta=np.zeros(N)
                    else:
                        theta=rng.uniform(-pi,pi,N)
                    M=make(theta,2*pi*run/4 if run<4 else rng.uniform(-pi,pi))
                    h=np.diag(D)+A*M
                    vals=la.eigvalsh(h,subset_by_value=[-1.,1.])
                    v=np.searchsorted(vals,-.25)
                    if v: edges[0]=max(edges[0],vals[v-1])
                    if v<len(vals): edges[1]=min(edges[1],vals[v])
            print(f"A={A:.3f} t={t} sampled gap for kappa from {-edges[1]:.6f} to {-edges[0]:.6f}",flush=True)
if __name__=="__main__":
    fulltest()
