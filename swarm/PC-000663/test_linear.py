"""Finite checks of the three scales, field-linear perturbations, and
fixed-array estimates. Double precision except for the exponent tests."""
from fractions import Fraction as F
from math import log,exp
from itertools import product
import numpy as np
from numpy.linalg import norm, eigvalsh, eigh, svd
from test_chain import spins, hamiltonian
from test_noise import P,twirl

rng=np.random.default_rng(82177)
def trnorm(M):
    return np.sum(svd(M,compute_uv=False))

def interpolation():
    worst=0
    cond=0
    cnt=0
    for n,l in [(40,24),(100,40),(150,80)]:
        for rep in range(50):
            x=rng.uniform(.25,.75,n)
            starts=np.sort(rng.choice(n-l+1,l//6,replace=False))
            s=len(starts)
            columns=starts[:,None]+np.arange(l)
            D=x[columns]
            mark=rng.integers(n)
            indexes=mark-starts
            slots=indexes[(indexes>=0)&(indexes<l)]
            A=np.vstack((D,np.ones((1,l)),np.eye(l)[slots]))
            minimum=min(svd(A,compute_uv=False))
            assert minimum>1.e-7 and log(minimum)>-110*n
            cond=max(cond,1/minimum)
            for i in [0,len(A)-1]:
                if i==s: continue
                y=np.eye(len(A))[i]
                u=np.linalg.lstsq(A,y,rcond=None)[0]
                assert abs(sum(u))<1.e-11
                worst=max(worst,max(abs(A@u-y)))
                cnt+=1
            # transpose of convolution, all rows even with arbitrary missing columns
            v=rng.normal(size=s); v/=norm(v)
            T=np.zeros((l,n))
            for a,r in zip(starts,v):
                T[:,a:a+l]+=r*np.eye(l)
            T=np.delete(T,slots,axis=0)
            m=min(svd(T,compute_uv=False))
            assert log(m)>-2*n*log(2)
    # check near-sharp polynomial product ratio with binomial coefficients
    from math import comb
    for k in [2,5,8,13]:
        p=np.array([comb(k,j) for j in range(k+1)])
        q=p*((-1)**np.arange(k+1))
        assert norm(np.convolve(p,q))>=2.**(-2*k)*norm(p)*norm(q)
    print("translated value and derivative systems",cnt,
          "worst residual",f"{worst:.3g}","largest inverse norm",round(cond,4))

def responses(M,B,p,q):
    E,U=eigh(M)
    V=U.conj().T@B@U
    R=[]
    a=[]
    for k in [p,q]:
        mask=np.arange(len(E))!=k
        a.append(U[:,mask]@(V[mask,k]/(E[k]-E[mask])))
        J=np.outer(a[-1],U[:,k].conj())
        R.append(J+J.conj().T)
    return U,E,R[0]-R[1],a

def linear():
    n,l=7,5
    i=3
    theta=rng.uniform(.25,.75,n)
    y=rng.normal(size=l)
    v=rng.normal(size=l)
    w=.016
    T=np.array([np.diag(np.prod(spins(n)[:,np.array([0,1,3])+t],axis=1))
                for t in range(n-l+1)])
    rows=np.arange(n-l+1)[:,None]+np.arange(l)
    def M(theta,y):
        G=y-y.mean()
        return hamiltonian(2*theta)[0]+w*np.einsum('i,imn->mn',theta[rows]@G,T)
    def D(y):
        s=np.eye(n)[i]
        return M(s,y)-M(s*0,y)
    j,k=43,89
    h=M(theta,y)
    U,E,R,a=responses(h,D(y),j,k)
    s=U[:,j]
    r=U[:,k]
    f=np.einsum('x,txy,y->t',s,T,s)-np.einsum('x,txy,y->t',r,T,r)
    H=np.einsum('xy,tyx->t',R,T)
    u=v-v.mean()
    B=(np.eye(n)[i][rows]@u)@f
    C=(theta[rows]@u)@H
    def df(y):
        U=eigh(M(theta,y))[1]
        return U[:,j]@D(y)@U[:,j]-U[:,k]@D(y)@U[:,k]
    a=1.e-5
    estimate=(df(y+a*v)-df(y-a*v))/(2*a)
    assert abs(estimate-w*(B+C))<1.e-6
    assert norm(M(theta+.34,y)-h-.34*np.diag(np.sum(spins(n),axis=1)))<1.e-11
    print("mixed derivative direct, induced, finite difference",
          *[round(x,9) for x in [w*B,w*C,estimate]])

def localized():
    # Charge preserving complex core with a nearly disjoint exterior.
    s=4; n=6
    H=hamiltonian(np.array([1.34,-.19,.21,-.91]))[0]
    X=rng.normal(size=H.shape)+1j*rng.normal(size=H.shape)
    H=H+twirl(X+X.conj().T,s)/6
    D=np.diag(spins(2)@np.array([12.,5.]))
    M=np.kron(H,np.eye(4))+np.kron(np.eye(16),D)
    p,q=6,9
    mags,errs=[],[]
    for eps in [0,1.e-4,1.e-5]:
        A=M+eps*P([3,0,0,3,3,0])+eps*twirl(P([0,0,0,1,1,0]),n)
        Z=P([0,3,0,0,0,0])
        U,E,R,a=responses(A,Z,p,q)
        var=1-abs(U[:,p].conj()@Z@U[:,p])**2
        assert trnorm(R)>=(var**.5)/(E[-1]-E[0])
        assert sum(norm(x) for x in a)<=2*trnorm(R)
        comp=np.arange(3,64,4)
        Y=R[np.ix_(comp,comp)]
        A1,V=eigh(Y)
        O=(V*np.sign(A1))@V.conj().T
        op=np.kron(O,P([3,3]))
        m=np.trace(R@op).real
        assert abs(m)>.95*trnorm(R)
        assert abs(m-np.trace(twirl(op,n)@R))<1.e-10
        remote=twirl(P([0,0,0,0,3,0]),n)
        a0=abs(U[:,p].conj()@remote@U[:,q])
        a1=abs(np.trace(remote@R))
        assert max(a0,a1)<1000*eps+1.e-10
        errs.append(float(max(a0,a1)))
        mags.append(float(m))
    print("fixed-array trace response",round(mags[0],5),
          "remote errors",*[f"{x:.2g}" for x in errs])

def scales():
    q=[F(1,10**28)]
    e=[]
    for i in range(3):
        e.append(q[i]/10**34)
        q.append(e[-1]/10**12)
    assert 2500*q[0]>210*q[0] and 400*q[1]>210*q[1]
    assert 1200*q[2]>420*q[2]
    assert 1200*q[2]<e[1]/1000
    assert 400*q[1]<e[0]/100
    for i in range(3):
        assert 128*q[i]<150*q[i]<200*q[i]
        LW=10**7/e[2]
        assert 1000<e[i]*LW/1000
    for n in [100,300,1000,10000]:
        for l in [n//4,n//2,n]:
            p=l-l//6
            assert (l//6+1)*101*n-p*(100*n-2*n*log(2)-log(10*n))<-20*n*l
            assert 2*(12+1+1)*n<256*n/6
    print("power, section and convolution net margins passed")

interpolation()
linear()
localized()
scales()
