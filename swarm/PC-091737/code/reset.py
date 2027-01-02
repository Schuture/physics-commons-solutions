"""Finite checks for the mixed-state cubic-error bound. No asymptotic extrapolation.
Gaussian integer data are handled by SymPy in the exact check.
Run with OPENBLAS_NUM_THREADS=1 from the run root.
"""
from itertools import product
from functools import lru_cache
import numpy as np
import sympy as sym
from sympy import I
from math import sqrt

def exact_case(L,u,flags,maxk):
    """Unnormalized powers K=t L tested on each number block. Strip t^(j+1)
    and multiply both occupation coordinates by the square root of their
    factorial. Then every quantity is a Gaussian integer. The directions
    need not be normalized for the homogeneous equality.
    """
    n=len(flags)
    Iset=range(n)
    def simp(A):return A.applyfunc(sym.expand)
    @lru_cache(None)
    def perm(x,y):
        if sum(x)!=sum(y):return 0
        if not sum(x):return 1
        i=next(i for i in Iset if x[i])
        a=x[:i]+(x[i]-1,)+x[i+1:]
        return sym.expand(sum(y[j]*L[i,j]*perm(a,y[:j]+(y[j]-1,)+y[j+1:])
                              for j in Iset if y[j]))
    occ=[x for x in product(range(maxk+2),repeat=n)
         if sum(x)<=maxk+1 and all(not flags[i] or x[i]<=1 for i in Iset)]
    loc={x:j for j,x in enumerate(occ)}
    N=len(occ)
    rho=sym.SparseMatrix(N,N,lambda i,j:perm(occ[i],occ[j]))
    R=[]
    a=[]
    for i in Iset:
        C=sym.zeros(N,N)
        A=sym.zeros(N,N)
        for j,x in enumerate(occ):
            y=x[:i]+(x[i]+1,)+x[i+1:]
            if y in loc:
                C[loc[y],j]=y[i]
                A[j,loc[y]]=1
        R.append(sym.SparseMatrix(C))
        a.append(sym.SparseMatrix(A))
    def creator(z):
        return simp(sum((z[i]*R[i] for i in Iset),sym.SparseMatrix(N,N,{})))
    C=[creator(L[:,j]) for j in Iset]
    v=simp(L*u)
    r=sym.expand((u.H*v)[0])
    D=sym.diag(*[flags[i]*u[i].conjugate()*v[i] for i in Iset])
    B=sym.diag(*[flags[i]*u[i].conjugate() for i in Iset])
    H=simp(v*v.H-2*(D*L+L*D.H)+2*B*L.multiply_elementwise(L)*B.H)
    A=sum((u[i].conjugate()*a[i] for i in Iset),sym.SparseMatrix(N,N,{}))
    actual=simp(A*rho*A.H)
    derivative,S,T,J=[sym.SparseMatrix(N,N,{}) for _ in range(4)]
    sq=[simp(c*c) for c in C]
    for i in Iset:
        if flags[i]:
            S+=u[i].conjugate()*simp(R[i]*rho*sq[i].H)
        for j in Iset:
            derivative+=H[i,j]*simp(R[i]*rho*R[j].H)
            if not flags[i]*flags[j]:continue
            w=u[i].conjugate()*u[j]
            T+=w*L[i,j]*simp(R[i]*C[j]*rho*C[i].H*R[j].H)
            J+=w*simp(R[i]*sq[j]*rho*sq[i].H*R[j].H)
    first=creator(v)*simp(S)
    residual=simp(actual-r*rho-derivative+first+first.H-4*T-J)
    d=sum(sum(x)<=maxk for x in occ)
    valid=[j for j,x in enumerate(occ) if sum(x)<=maxk]
    assert residual.extract(valid,valid).is_zero_matrix
    return sum(sum(x)==sum(y)<=maxk for x in occ for y in occ),d

def exact():
    B=sym.Matrix([[2,I+1,-I],[1-I,2,1],[1,I,1-I]])
    L=(B*B.H+sym.eye(3)).applyfunc(sym.expand)
    u=sym.Matrix([1+I,2-I,-1+2*I])
    count=0
    for flags in product([0,1],repeat=3):
        m,_=exact_case(L,u,flags,3)
        count+=m
    print("exact projected jump expansion, constraint sets and entries",8,count)

def update(L,u,pi,s):
    n=len(u)
    v=L@u
    r=np.vdot(u,v).real
    B=pi*u.conj()
    D=B*v
    H=np.outer(v,v.conj())-2*(D[:,None]*L+L*D.conj())+2*np.outer(B,B.conj())*L**2
    target=L+H/r
    vals,vec=np.linalg.eigh(L)
    root=(vec*np.sqrt(vals))@vec.conj().T
    inv=(vec/np.sqrt(vals))@vec.conj().T
    T=np.stack([np.outer(u,e)+np.outer(e,u)-2*np.diag(pi*u*e) for e in np.eye(n)])
    G=np.array([(root@t@root.T).ravel()/sqrt(2*r) for t in T]).T
    assert np.linalg.norm(G.conj().T@G-target)<2e-10
    F=1-2*D/r
    a=root@u/sqrt(r)
    for j in range(n):
        z=inv[:,j]
        y=(np.outer(a,z)+np.outer(z,a)).ravel()/sqrt(2)
        d=G.conj().T@y-(F*np.eye(n)[:,j]+v*u[j].conj()/r)
        assert np.linalg.norm(d)<2e-10
    star=target+s*np.outer(v,v.conj())
    vals,vec=np.linalg.eigh(star)
    return (vec*np.clip(vals,s,4))@vec.conj().T, np.trace(H).real

def numerical():
    rng=np.random.default_rng(901)
    m,n=21,11
    s=0.008
    def cn(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
    V=np.linalg.qr(cn((m,n)))[0]
    h=(abs(V)**2).sum(axis=1)
    checked=0
    for j in range(12):
        L=np.eye(n,dtype=complex)
        pi=rng.integers(0,2,n)
        for step in range(14):
            i=rng.choice(m,p=h/n)
            u=V[i].conj()/sqrt(h[i])
            L,_=update(L,u,pi,s)
            checked+=1
    print("numerical complex Gram maps and dual identities",checked,checked*n)
    # Near a single nonzero component, or two of them, including complex phases
    for k in range(1,14):
        for first in [0.5,1-2**(-k)]:
            L=np.eye(n)
            u=cn(n);u=u/np.linalg.norm(u[2:])*sqrt((1-first)*2.**(-k))
            u[0]=1j*sqrt(first)
            u[1]=sqrt((1-first)*(1-2.**(-k)))
            out,_=update(L,u,np.ones(n),s)
            assert np.linalg.eigvalsh(out)[0]>=s-2e-12
    print("near-singular numerical update checks",26)

if __name__=="__main__":
    exact()
    numerical()
