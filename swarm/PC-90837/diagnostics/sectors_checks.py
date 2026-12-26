"""Finite tests of the field comparison, stable minor, and twisted interpolation."""
from math import pi, exp, sqrt, log
from itertools import product, combinations
from functools import reduce
import numpy as np
from scipy.sparse import kron,eye
from scipy.linalg import eigvalsh,expm
from uv_checks import heisenberg
from doubling_checks import basis
rng=np.random.default_rng(38415)
def svd():
    worst=0.
    for n in [2,3,6,10]:
        for h in range(40):
            c=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            c/=np.linalg.norm(c)
            l=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            l+=l.conj().T.copy()
            b=rng.normal()
            u,s,v=np.linalg.svd(c)
            p=(u*s)@u.conj().T
            q=(v.conj().T*s)@v
            a=u.conj().T@l@u
            h=v@l@v.conj().T
            lhs=np.linalg.norm(l@c-c@l-b*c)**2
            rhs=.5*(np.linalg.norm(l@p-p@l)**2+np.linalg.norm(l@q-q@l)**2)
            err=lhs-rhs-np.sum(s**2*np.abs(np.diag(a-h)-b)**2)-np.sum(2*np.outer(s,s)*np.abs(np.triu(a-h,1))**2)
            assert lhs+1e-12>=rhs
            worst=max(worst,abs(err))
    print("polar comparison identity, worst error",worst)
    assert worst<1e-10
def minor():
    for c in [.05,.5,2.]:
        A=np.array([[0,1+c,c,1],[1+c,0,1,c],[c,1,0,1+c],[1,c,1+c,0]])
        ev=eigvalsh(A)
        print("pair Hessian spectrum c",c,ev)
        assert ev[-1]>0 and ev[-2]<1e-12
    for n in [1,2]:
        D=n+1
        W=4*n
        spin=np.array(list(product(range(D),repeat=4)))
        idx=np.arange(2**W)
        words=(idx[:,None]>>np.arange(W)[None,:])%2
        ms=words.reshape(-1,4,n).sum(-1)
        i=ms@(D**np.arange(3,-1,-1))
        q=np.bincount(i)
        p=(-1.)**(spin[:,0]+spin[:,2])
        H=heisenberg(n*.5,4).toarray()
        slack=10.
        for r in [.3,.8,3.]:
            V=expm(-r*H)*np.outer(p,p)
            V/=np.sqrt(np.outer(q,q))
            h=V[i[:,None],i]
            assert h.min()>=-1e-10
            for x in idx[words.sum(-1)==2*n]:
                for a,b in product(np.where(words[x]==1)[0],np.where(words[x]==0)[0]):
                    I=x^(1<<a)
                    U=x^(1<<b)
                    y=I^(1<<b)
                    bc=h[x,x]*h[y,y]
                    d=bc-h[x,y]**2
                    bound=2*sqrt(bc*h[I,I]*h[U,U])
                    slack=min(slack,(bound-d)/bc)
                    assert d>=-1e-11*bc and d<=bound+1e-11*bc
        print("twice spin",n,"minimum relative upper-bound slack",slack)
def energies(S,n):
    H=heisenberg(S,n)
    D=int(2*S)+1
    digits=np.arange(D**n)
    mag=np.rint(n*S-sum((digits//D**k)%D for k in range(n))).astype(int)
    byM=[eigvalsh(H[mag==k][:,mag==k].toarray()) for k in range(int(n*S)+1)]
    g=byM[1][0]-byM[0][0]
    print("length, spin, gap, 2/n, neutral second minus triplet",n,S,g,2/n,byM[0][1]-byM[1][0])
    assert min(x[0]-byM[0][0]-2*j*j/n for j,x in enumerate(byM))>=-1.e-10
    assert abs(byM[0][1]-byM[1][0])<1.e-11
    for k,v in enumerate(byM[:-1]):
        assert v[1]>=.5*(byM[abs(k-1)][0]+byM[k+1][0])-1.e-11
    return byM
def twisted_matching():
    S=1
    b=.3
    n=4
    M=basis(S)
    R=np.diag([-1,1,-1])
    def bond(i):
        return sum(reduce(np.kron,[a if j in (i,(i+1)%n) else M[0] for j in range(n)]) for a in M[1:])
    U=reduce(np.kron,[R]*n)
    target=np.trace(U@expm(-b*heisenberg(S,n).toarray())).real
    err=[]
    for J in range(1,6):
        v=[b/J*bond(j) for j in range(4)]
        Y=np.eye(3**4)+sum(v)+v[0]@v[2]+v[1]@v[3]
        ans=np.trace(U@np.linalg.matrix_power(Y,J))
        hist=np.array(list(product(range(4),repeat=J)))
        t=np.array([np.trace(R@reduce(np.matmul,[M[j] for j in row]))*(b/J)**(np.sum(row!=0)/2) for row in hist])
        assert max(abs(t.imag))<1e-12
        w=hist[:,None,:]+hist[None,:,:]
        bad=((hist[:,None,:]>0)&(hist[None,:,:]>0)).any(axis=2)
        w[bad,:]=0
        B=t.real[w@np.array([4**j for j in reversed(range(J))])]
        B[bad]=0.
        mat=np.sum((B@B)**2)
        assert abs(mat-ans)<=1e-10 and mat>=1-1e-12
        err.append(abs(ans-target))
        print("J",J,"twisted sum",mat,"matching error",abs(ans-mat),"target",target)
    assert err[-1]<err[0]
def moments():
    e={n:energies(1,n) for n in (4,6,8)}
    def f(n,t,phase=False):
        val=e[n][0][0]
        ans=sum((1 if j==0 else 2)*(-1 if phase and j%2 else 1)*np.exp(-t*(a-val)).sum() for j,a in enumerate(e[n]))
        return log(ans)-t*val
    for t in [.6,1.,2.,5.,8.,20.]:
        u=8;v=4;n=6
        t0=t/3
        p=4*f(v,t0)-f(2*v,2*t0)
        q=2*f(v,t)-f(2*v,t)
        pp=2*f(n,t0)-f(n,2*t0)
        g=e[n][1][0]-e[n][0][0]
        frac=1-exp(f(n,t,True)-f(n,t))
        low=4*exp(-t*g-f(n,t)-t*e[n][0][0])
        ef=1-exp(f(u,t,True)-f(u,t))
        lim=-(2-n/u)*log(1-ef)+(u-n)/(u-v)*q
        print("temperature inverse",t,"magnetic deficit between bounds",low,frac,lim)
        assert q<=t/t0*p+1e-10 and pp<=4*p+1.e-10
        assert low<=frac+1e-10 and frac<=lim+1e-10
        assert f(n,t,True)<=.5*(f(4,t,True)+f(8,t,True))+1e-10
if __name__=='__main__':
    svd();minor();twisted_matching()
    for S,n in [(.5,6),(2,4),(1.5,6)]:energies(S,n)
    moments()
