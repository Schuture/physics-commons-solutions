"""Compressed projection, inertia chain and angle cutoffs, with mild constants."""
import os
for s in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm,eigh,eigvalsh,svd
rng=np.random.default_rng(9024)
def rn(a,b):
    return rng.normal(size=(a,b))+1j*rng.normal(size=(a,b))
def rndh(n):
    A=rn(n,n)
    A=A+A.conj().T
    return A/norm(A,2)
def wt(H,t):
    u,Q=eigh(H)
    return (Q/np.sqrt(t+abs(u)))@Q.conj().T
def n(X):
    return np.minimum(1,svd(X,compute_uv=False)**2).sum()
def gapct(H,t):
    return np.sum(abs(eigvalsh(H))<t)
def run():
    a=.01; h=1.e-12*a*a
    # Double precision does not resolve true h. The algebra scales after
    # division by sqrt(h), so test larger h with the same angular ratio.
    for eta in [1.e-4,1.e-8,1.e-12]:
        b=eta**2/1000
        p=1.+rng.uniform(-b,b,5000)
        r=1.+rng.uniform(-b,b,5000)
        th=rng.uniform(0,3.,5000)*np.sqrt(eta)
        w=p+r*np.exp(1j*th)
        v=(np.abs(w)>2-2*eta)
        assert np.max(abs(np.angle(w[v]))+1.e-5*np.sqrt(eta/1.e-12))<1.e-3*np.sqrt(eta/1.e-12)
        assert max(abs(.5*(p-r*np.exp(1j*th)))[v]**2)<3.*eta
        assert max(abs(np.angle(w[v])-th[v]))<3.*np.sqrt(eta)
        print('h %.2g max direction error/sqrt(h) %.4g'%(eta,np.max(abs(np.angle(w[v])))/np.sqrt(eta)))
    mr=np.zeros(6)
    for i in range(500):
        d=26
        delta=10.**rng.uniform(-5,-2)
        t=delta**rng.uniform(1.12,1.95)
        b=.3
        f=rng.uniform(-b,b,d)
        f[:6]=rng.uniform(-t,t,6)
        D=np.diag(f)-delta*rndh(d)
        S=D-delta*rndh(d)
        V=rndh(d)
        H=S-delta*V+.2*t*rndh(d)
        R=wt(S,t)
        Rd=wt(D,t)
        K=delta*R@V@R
        assert gapct(D,t/3)<=gapct(S,t)+8*n(Rd@(D-S)@Rd)+1.e-9
        # Includes H with nonzero count in the larger interval
        assert gapct(S,t)<=gapct(H,4*t)+8*n(K)+1.e-9
        p=(abs(f)<b/4)
        wc=norm(R[~p],2)
        assert wc<8/b
        Q=np.diag(p.astype(float))
        T=(Q+.5*delta*rndh(d))
        U=T@T.conj().T
        Y=delta*R@U@V@U@R
        err=norm(Y-K,2)
        assert err<=16/b*delta/np.sqrt(t)+5*delta**2/t
        Vt=T.conj().T@V@T
        rf=np.sqrt(abs(f)+t)
        W=rf[:,None]*(T.conj().T@R)
        Y1=Vt/(rf[:,None]*rf[None,:])
        assert norm(Y-delta*W.conj().T@Y1@W)<1.e-11
        ratio=norm(Y,'fro')/(delta*norm(W,2)**2*norm(Y1,'fro'))
        assert ratio<=1.+1.e-8
        mr=np.maximum(mr,[wc*b,norm(W,2),ratio,err/(16/b*delta/np.sqrt(t)+5*delta**2/t),
                          gapct(S,t),gapct(S,t)-gapct(H,4*t)])
    print('max b times far norm, weighted norm, HS ratio, cutoff ratio, counts',np.round(mr,6))
    # Stress inertia change at exact endpoints and high ranks.
    for d in (9,40):
        for i in range(400):
            t=1.
            S=np.diag(rng.choice([0.,1.,-1.,.999,-.999,1.e4,2.,-4.,-1.e4],d))
            R=wt(S,t)
            B=rndh(d)
            H=S+10**rng.uniform(-1,3)*B
            assert gapct(S,t)<=gapct(H,4*t)+8*n(R@(S-H)@R)
    print('PASS')
if __name__=='__main__':
    run()
