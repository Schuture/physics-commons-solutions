"""True-law F4 statistics at f=1. This draws a spectrum statistic
under the joint experiment, not a mask for a given circuit.
Run in single-thread BLAS. All estimates in this file are numerical.
"""
from math import sqrt
import numpy as np
from multiprocessing import Pool

def gaussian_frame(rng, m, k):
    Z=rng.standard_normal((m,k,2))
    Q,R=np.linalg.qr(Z[:,:,0]+1j*Z[:,:,1],mode="reduced")
    d=np.diag(R)
    return Q*(d/abs(d))[None,:]

def tilted(rng,m,k,nu):
    assert 2<=k<m
    n=2*rng.negative_binomial(k/2,1/(1+nu))
    if n==0: return [0.,0.,0.]
    h=rng.hypergeometric(m,n-1,n)
    tau=rng.beta(k+n,m-k)
    ell=tau*sqrt(rng.beta(1+n/2,(k-1)/2))
    u=np.zeros(k,dtype=complex)
    u[0]=sqrt((tau+ell)/2)
    u[1]=1j*sqrt((tau-ell)/2)
    # First row of R is u^*, other rows have joint active Gram I-u u^*.
    # Draw only the active part of the conditional Haar complement.
    V=gaussian_frame(rng,m-1,k)[:h-1]
    G=V-((V@u)[:,None]*u.conj()[None,:])/(1+sqrt(1-tau))
    A=np.vstack((u.conj(),G))
    vals=np.linalg.svd(A@A.T,compute_uv=False)**2
    return [h/m,vals[0],vals[1] if h>1 else 0.]

def full(rng,m,k,nu):
    R=gaussian_frame(rng,m,k)
    B=R@R.T
    size=1<<m
    law=np.empty(size)
    stats=np.zeros((size,3))
    for mask in range(size):
        J=[i for i in range(m) if (mask>>i)&1]
        D=B[np.ix_(J,J)]
        x=np.linalg.svd(D,compute_uv=False)**2
        law[mask]=(1+nu)**(-k/2)*np.prod(1-x*(nu/(1+nu)))**(-.5)
        stats[mask,0]=len(J)/m
        stats[mask,1:1+min(2,len(J))]=x[:2]
    for i in range(m):
        p=law.reshape(-1,2,1<<i)
        p[:,1,:]-=p[:,0,:]
    assert abs(law.sum()-1)<1.e-12 and law.min()>-1.e-12
    return law@stats

def batch(row):
    method,m,k,nu,seed,trials=row
    rng=np.random.default_rng(seed)
    sample=full if method=="full" else tilted
    return np.array([sample(rng,m,k,nu) for _ in range(trials)])

def limits(m,k,nu):
    alpha=k/m
    rho=alpha*nu
    p=rho/(1+rho)
    # chi=1/p. Positive root of the F4 derivative equation.
    b=alpha*(1-3*p)
    x=2*p*alpha/(b+sqrt(b*b+4*(2-alpha-2*p)*alpha*p))
    def t2(y): return (p+y)**2*(alpha+y)/(y*(1+y)**2)
    return p,t2(rho),t2(x)

if __name__=='__main__':
    print('method m k nu reps seed_base | means h/m L1 L2 | SE | medians L1 L2')
    with Pool(4) as pool:
        for i,(method,m,k,nu,runs) in enumerate([
            ('full',8,2,4,1024), ('tilted',8,2,4,16384),
            ('tilted',120,12,1,1024), ('tilted',480,48,1,512),
            ('tilted',1200,120,1,256), ('tilted',2400,240,1,96)
        ]):
            seed=7213500+10000*i
            rows=[(method,m,k,nu,seed+j,runs//16) for j in range(16)]
            a=np.concatenate(pool.map(batch,rows))
            def fmt(xs): return ' '.join(f'{x:.7f}' for x in xs)
            mean=a.mean(0)
            se=a.std(0,ddof=1)/sqrt(len(a))
            print(method,m,k,nu,runs,seed,'|',fmt(mean),'|',fmt(se),'|',fmt(np.median(a,0)[1:]),flush=True)
            if i==0: m0,s0=mean,se
            if i==1: print('cross-check differences in combined SE',fmt((mean-m0)/np.hypot(s0,se)),flush=True)
    print('alpha=0.1 nu=1 limits p b_plus b_edge',fmt(limits(120,12,1)))
