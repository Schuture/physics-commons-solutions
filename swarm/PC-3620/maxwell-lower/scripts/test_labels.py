"""Dirichlet label comparisons, endpoint cases, and the finite sampling estimates."""
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import root
rng=np.random.default_rng(321)
a=.00045

def label_trials():
    worst=0.; gather=0.; sl=0.;worstsum=0;slabs=0
    for _ in range(1000):
        # projected Dirichlet operators kinetic/mu + Hermitian matrix, ||Q||<=a
        s=rng.uniform(.01,.495)
        la=rng.uniform(1.005,1.995)
        c=rng.uniform(.01,.99)*la
        k=np.array([(la+c)*s,c*(1-2*s),(la-c)*(1-s)])
        def task(t):
            num=rng.integers(1,6); T=t*(np.arange(1,9)/num)**2
            Q=rng.normal(size=(8,8)); Q+=Q.T; Q*=a/np.linalg.norm(Q,2)
            def g(mu):
                return eigvalsh(np.diag(T/mu)+Q,check_finite=False)[num-1]
            return g
        g=[task(t) for t in k]
        tau=1e-6
        def solve(u):
            errs=u*tau
            def residual(t):
                l,b,w=t
                return np.array([g[0](l+b)-w,g[1](b)-1+2*w,g[2](l-b)-1+w])-errs
            y=root(residual,[la,c,s],tol=1e-11)
            assert np.max(np.abs(y.fun))<tau*1e-3
            return y.x
        l,b,w=solve(rng.choice([-1,1],3))
        L,B,W=solve(rng.choice([-1,1],3))
        if min(l-b,L-B,b,B)<0:continue
        worst=max(worst,abs(l-L)/(200*tau))
        for F,x,y in zip(g,[l+b,b,l-b],[L+B,B,L-B]):
            if abs(x-y)>1e-8:
                sl=max(sl, abs(y*F(y)-x*F(x))/abs(y-x)/a)
        slabs+=1
        # grazing comparison at parameters near zero, using exactly solvable
        # constant shifted free labels with deliberately perturbed constraints.
        d=10**rng.uniform(-9,-3)
        l=la
        b=(l-d) if rng.integers(2) else d
        mu=np.array([l+b,b,l-b])
        vals=np.array([s,1-2*s,1-s])
        q=a*rng.uniform(-1,1,3); exact=mu*(vals+q)
        aa=np.array([2*l,l,l]) if b>.5*l else np.full(3,l)
        approx=exact/aa-q
        F=2*approx[0]+approx[1] if b>.5*l else approx[0]+approx[2]
        gather=max(gather,abs(F-1)/(10*d))
        worstsum=max(worstsum,np.abs(np.dot(mu,vals)-l))
    print('synthetic label pairs',slabs,'max diameter/(200 tau)',worst)
    print('max weighted slope / amplitude',sl,'max grazing error/(10 d)',gather,'free sum identity error',worstsum)
    assert max(worst,sl,gather)<1 and worstsum<1e-10

def compression():
    # Halfspace dichotomies counted by hyperplane recursion; scalar tail
    # probabilities compared with the conditional paired-swap estimate.
    from math import comb,exp
    worst=0; margin=1e9
    for K in range(1,50):
        for nonzero in range(1,K+1):
            for j in range(nonzero//2+1,nonzero+1):
                d=(2*j-nonzero)/K
                m=nonzero/K
                pr=sum(comb(nonzero,k) for k in range(j,nonzero+1))/2**nonzero
                worst=max(worst,pr*np.exp(K*d*d/(2*m)))
    from scipy.spatial import ConvexHull
    # condition (distance > t) is a halfspace in the 9 matrix entries
    z=rng.normal(size=(20,3,3))
    U=np.cosh(.43); V=np.sinh(.43)
    x=np.array([U,V,0]);y=np.array([U,0,V])
    l=np.einsum('i,bij,j->b',y*np.array([1,-1,-1]),z,x)
    err=abs(l-z.reshape(-1,9)@np.outer(y*np.array([1,-1,-1]),x).ravel()).max()
    print("paired-swap tail / bound max",worst,"hypersurface linearization error",err)
    assert worst<=1 and err<1e-12
    # uniform lower comparison on a finite law with overlapping halfspaces
    X=rng.normal(size=(400,9))
    Q=rng.normal(size=(200,9))
    values=(X@Q.T)>rng.uniform(-4,4,200)
    p=values.mean(0); al=.15; eta=.03
    sample=values[rng.integers(400,size=12000)].mean(0)
    print("toy empirical additive error / allowed max",np.max((p-sample)/(al*(p+eta))))
    assert np.all(sample>=(1-al)*p-al*eta)
if __name__=="__main__":
    label_trials()
    compression()
