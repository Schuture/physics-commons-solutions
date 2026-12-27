"""Exhaustive checks for a mixed-difference bound on connected correlations.
All partitions (including singletons) are used. The replica law is biased Bernoulli.
"""
import itertools,math
import numpy as np
from functools import lru_cache

@lru_cache(None)
def parts(r):
    if r==1:return (((0,),),)
    ans=[]
    for g in parts(r-1):
        for i,T in enumerate(g):
            ans.append(g[:i]+(T+(r-1,),)+g[i+1:])
        ans.append(g+((r-1,),))
    return tuple(ans)

def refines(P,Q):
    return all(any(set(b).issubset(B) for B in Q) for b in P)

def mob(p):return (-1)**(len(p)-1)*math.factorial(len(p)-1)

def validate(r,n,seed):
    rng=np.random.default_rng(seed)
    R=parts(r)
    init=tuple((i,) for i in range(r))
    top=(tuple(range(r)),)
    p=.36
    # assignments of the current input across replicas
    y=np.array(list(itertools.product([0,1],repeat=r))).T
    # test random observables, one per node, each depending jointly on all inputs
    X=rng.normal(size=(r,)+(2,)*n)
    shape=(2**r,)*n
    F=np.ones(shape)
    for i in range(r):
        F*=X[i][np.ix_(*(y[i] for _ in range(n)))]
    masses={t:0. for t in R}
    err=0.;null=0.;tv=0.;val=0.;disconnected=0.
    for pi in R:
        @lru_cache(None)
        def prob(I):
            a=np.ones(y.shape[1])
            for group in pi:
                j=sorted(set(group).intersection(I))
                if not j:continue
                a*=np.all(y[j]==y[j[0]],axis=0)*np.where(y[j[0]],p,1.-p)
            return a
        @lru_cache(None)
        def factor(groups):
            A=0.
            for rho in parts(len(groups)):
                t=1.
                for b in rho:
                    indices=tuple(sorted(i for i0 in b for i in groups[i0]))
                    t=t*prob(indices)
                A=A+mob(rho)*t
            return A
        @lru_cache(None)
        def step(tau):
            nonlocal err,null,tv
            terms={}
            for sigma in R:
                if not refines(tau,sigma):continue
                f=1.;merged=[]
                for T in sigma:
                    B=tuple(t for t in tau if t[0] in T)
                    f=f*factor(B)
                    if len(B)>1:merged.extend(B)
                for g in merged:
                    V=f.reshape((2,)*r).sum(axis=g)
                    null=max(null,float(np.max(abs(V))))
                tv=max(tv,float(np.sum(abs(f))))
                terms[sigma]=f
            err=max(err,float(np.max(abs(sum(terms.values())-prob(tuple(range(r)))))))
            return terms
        Z={init:F}
        for i in range(n):
            H={}
            for tau,T in Z.items():
                for sigma,t in step(tau).items():
                    M=np.tensordot(t,T,axes=(0,0))
                    H[sigma]=H.get(sigma,0)+M
            Z=H
        for tau,T in Z.items():
            masses[tau]+=mob(pi)*T
        Q=F
        for i in range(n):Q=np.tensordot(prob(tuple(range(r))),Q,axes=(0,0))
        val+=mob(pi)*Q
    disconnected=max(abs(float(v)) for t,v in masses.items() if t!=top)
    print(f'r={r} labels={n} partitions={len(R)} moment residual={err:.4g} zero marginal={null:.4g} TV max={tv:.5g} disconnected={disconnected:.5g} cumulant={float(val):.6g} connected error={abs(val-masses[top]):.5g}')
    assert max(disconnected,err,null,abs(masses[top]-val))<1.e-11
    for rho in R:
        assert sum(mob(pi) for pi in R if refines(rho,pi))==int(rho==top)

def diff_tests():
    # Discrete ball operators whose off diagonal entries depend on several labels.
    n=7; x=np.arange(n)
    rng=np.random.default_rng(87)
    D=x[:,None]-x
    H=np.exp(-np.sqrt(abs(D)))
    def mat(z):
        y=x+.012*H@z
        return .14/(1+(y[:,None]-y)**2)
    X=rng.normal(size=n)
    for m in range(1,6):
        ids=tuple(range(m))
        A={};R={}
        for t in itertools.product((0,1),repeat=m):
            u=X.copy()
            u[:m]=np.where(t,-u[:m],u[:m])
            A[t]=mat(u)+np.eye(n)
            R[t]=np.linalg.inv(A[t])
        def delta(T,which,fixed,after):
            i=list(which)
            v=0.
            for u in itertools.product((0,1),repeat=len(which)):
                t=[0]*m
                for a,b in zip(i,u):t[a]=b
                for a in fixed:t[a]=after
                v+=(-1)**(len(u)-sum(u))*T[tuple(t)]
            return v
        # Delta_I(AR)=sum_{J subset I} Delta_J A evaluated at 1 on I\J times
        # Delta_{I\J} R evaluated at 0 on J (discrete Leibniz rule).
        tot=0.;bound=0.
        for J in itertools.chain.from_iterable(itertools.combinations(ids,k) for k in range(m+1)):
            K=tuple(set(ids)-set(J))
            v=delta(A,J,K,1)@delta(R,K,J,0)
            tot+=v
            if J:bound+=np.linalg.norm(v,2)
        ar=np.linalg.norm(delta(R,ids,(),0),2)
        ab=bound*np.linalg.norm(R[tuple([1]*m)],2)
        print('mixed resolvent order residual, norm vs recursive bound',m,np.linalg.norm(tot),ar,ab)
        assert ar<ab+1.e-12 and np.linalg.norm(tot)<1.e-11

if __name__=='__main__':
    for r,N in [(2,4),(3,3),(4,3),(5,2)]:validate(r,N,r+N*6)
    diff_tests()
    print('All replica and mixed-difference tests passed.')
