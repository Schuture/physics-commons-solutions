"""High Pauli weight noise independent from site fields. Directional
derivatives, computational spectator projectors, and exponent checks.
"""
from math import comb,log,lgamma
from itertools import product
from functools import reduce
from fractions import Fraction as F
import numpy as np
from scipy.linalg import norm,expm,eigh
from test_chain import spins,hamiltonian,exchange

pauli=[np.eye(2),np.array([[0.,1],[1,0]]),np.array([[0.,-1j],[1j,0]]),np.diag([1.,-1.])]
def P(s):return reduce(np.kron,[pauli[i] for i in s])
def twirl(a,n):
    z=spins(n).sum(axis=1)
    return a*(z[:,None]==z[None,:])

def fourier(v):
    n=0
    while 1<<n<len(v):n+=1
    w=v.copy()
    for k in range(n):
        x=w.reshape((-1,2,1<<k))
        a,b=x[:,0].copy(),x[:,1].copy()
        x[:,0]=a+b; x[:,1]=a-b
    return w

def test_proj():
    rng=np.random.default_rng(10923)
    for n in [6,10,14,18]:
        words=np.arange(2**n,dtype=int)
        m=n//16
        wt=np.fromiter((int(i).bit_count() for i in words),int,count=len(words))
        c1,c2=rng.choice(len(words),2,replace=False)
        wt0=np.minimum(wt[c1^words],wt[c2^words])
        p=(wt0<=m).astype(float)
        coeff=fourier(p)/len(words)
        assert abs(coeff).max()<=p.mean()
        assert p.mean()<=2*sum(comb(n,i) for i in range(m+1))/2**n
        r=max(1,n//12)
        low=fourier(coeff*(wt<=r))
        high=p-low
        assert abs(low).max()<=sum(comb(n,i) for i in range(r+1))*p.mean()
        assert abs(fourier(high)[wt<=r]).max()<1.e-8
        assert min(high[c1],high[c2])>.5
        for c in [c1,c2]:
            # Any distribution with few mean errors suffices, correlations allowed.
            w=rng.random(len(words)); w*=.001/w.sum(); w[c]+=.999
            bad=wt[words^c]@w/n
            assert 1-p@w<=16*bad+1.e-13
        print("spectators %d, radius %d, truncation <=%d, sup lost %.6g"%(n,m,r,abs(low).max()))
    for n in range(16,501):
        s=sum(comb(n,i) for i in range(n//16+1))
        q=sum(comb(n,i) for i in range(n//64+1))
        assert log(2*s*q)-n*log(2)<log(2)-.3*n

def test_matrices():
    rng=np.random.default_rng(2122)
    n=4
    dirs=[]; weights=[]
    for tag in product(range(4),repeat=n):
        p=P(tag)
        b=twirl(p,n)
        assert norm(b,2)<1.+1.e-12
        w=sum(i!=0 for i in tag)
        if w<=1:continue
        dirs.append(b/4**n)
        weights.append(w)
    assert sum(norm(b,2) for b in dirs)<=1
    T=np.array(dirs)
    t=rng.uniform(-1.,1.,size=len(dirs))
    Y=np.einsum("i,ijk->jk",t,T)
    assert norm(Y-Y.conj().T)<1.e-12
    z=spins(n)
    for j in range(n):
        for k in range(1,4):
            sel=[0]*n; sel[j]=k
            assert abs(np.vdot(P(sel),Y))<1.e-12
    H=hamiltonian(rng.uniform(-7.,7.,n))[0]+Y
    E,U=eigh(H)
    assert np.min(np.diff(E))>1.e-7
    gradient=np.einsum("vm,tvw,wm->tm",U.conj(),T,U,optimize=True).real
    for j in rng.choice(len(t),10,replace=False):
        e1=eigh(H+1.e-4*T[j],eigvals_only=True)
        e2=eigh(H-1.e-4*T[j],eigvals_only=True)
        assert max(abs((e1-e2)/2.e-4-gradient[j]))<1.e-8
    # Generate an observable on a core of 2 spins and a high-weight
    # correction on the two spectators. Twirls preserve all expectations.
    s=np.array([0.,1.,1.,0.])/np.sqrt(2)
    f=np.array([0.,1.,-1.,0.])/np.sqrt(2)
    r=np.array([0.,1.,0.,0.])
    M=np.kron(np.outer(s,s),np.diag([-1.,1.,1.,-1.]))
    A=np.kron(s,r); B=np.kron(f,r)
    assert (A@M@A-B@M@B)>.99
    assert norm(M-twirl(M,n))<1.e-12
    d0=max(abs(A@Y@A-B@Y@B) for Y in T)
    assert d0>=.25*16**(-n)
    print("twirled directions %d, partial gradient and weight checks, witness %.5g"%(len(T),d0))
def exponents():
    K=100
    a=F(1,10**8);s=F(1,10**12)
    xi=a*s/(10**6*K)
    eta=xi*F(1,10**30*K**2)
    assert 1000*xi<a*s/(2*K)
    assert eta*10**25*K**2<xi and eta<xi/10**15
    assert 3*a<F(1,4)
    # W grows without bound. Test the powers symbolically, then one
    # representative log scale for absorbing constant exponential costs.
    lW=10**10/(s*eta)
    assert 1000 +s*lW/2*(3*a-F(1,4))*eta/2 < 0
    assert log(4)+float((lW/2+10)*xi)<float(a*s*lW/(4*K))
    print("sample scale powers and room for entropy losses passed")
if __name__=='__main__':
    test_proj()
    test_matrices()
    exponents()
