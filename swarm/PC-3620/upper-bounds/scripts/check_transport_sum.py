#!/usr/bin/env python3
"""Small-matrix tests of the half-plane minor and separable-medium estimates."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.linalg import svdvals,eigh,norm,expm
from math import sqrt,pi,log
rng=np.random.default_rng(115719)
stats={}
def ck(name,x,y=1.,eps=5e-10):
    assert x<=y+eps*max(abs(y),1.),(name,x,y)
    n,r=stats.get(name,(0,0))
    stats[name]=(n+1,max(r,x/y if y else 0))
def eq(name,X,Y,eps=1e-8):
    ck(name,norm(X-Y),eps*max(1.,norm(Y)),1e-16)
def random_hermitian(n):
    U=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (U+U.conj().T)/np.sqrt(n)
def ext_power(A,k):
    # Induced generator on exterior power by column replacement
    import itertools
    n=len(A)
    cols=list(itertools.combinations(range(n),k))
    ind={t:i for i,t in enumerate(cols)}
    R=np.zeros((len(cols),len(cols)),complex)
    for j,c in enumerate(cols):
        for b,v in enumerate(c):
            for u in range(n):
                y=list(c)
                y[b]=u
                if len(set(y))!=k: continue
                m=sum(i1>i2 for l,i1 in enumerate(y) for i2 in y[l+1:])
                R[ind[tuple(sorted(y))],j]+=(-1)**m*A[u,v]
    return R
def finite():
    absc,w=np.polynomial.legendre.leggauss(1200)
    for case in range(12):
        n=5
        # Descending velocities, including ties.
        v=np.array([1.1,.8,0.,0.,-.7])
        if case%3: v+=np.array([.01,.08,.2,-.1,-.01])
        V=np.diag(v)
        A=random_hermitian(n)
        s=rng.uniform(.3,5)
        def prop(x): return expm(-1j*s*(A+2*x*V))
        d=abs(v[:,None]-v[None,:])
        nsets=[i+1 for i in range(n-1) if v[i]>v[i+1]]
        costs={k:0. for k in nsets}
        c1=0.;c2=0.
        for x,h in zip(30*absc,30*w):
            U=prop(x)
            for k in nsets:
                m=U[:k,:k]
                T=(abs(U[k:,:k])**2).sum()
                L=np.linalg.slogdet(m)[1]
                ck('outflow versus logarithm',T,-2*L)
                costs[k]+=-2*h*L
            c1+=h*np.sum(abs(U)**2*d)
            c2+=h*norm(V@U-U@V)**2
        mass=(norm(A)**2-np.sum(np.real(np.diag(A))**2))
        ck('integrated velocity transport',c1,pi*s*mass,1e-7)
        ck('integrated square transport',c2,pi*s*np.max(d)*mass,1e-7)
        for k in nsets:
            eta=np.sum(abs(A[:k,k:])**2/d[:k,k:])
            ck('integral of one cut loss (quadrature)',costs[k],pi*s*eta,5e-3)
            c=ext_power(A,k)
            g=ext_power(V,k)
            D=(g[0,0]*np.eye(len(g))-g)[1:,1:]
            ck('exterior damping gap',v[k-1]-v[k],eigh(D,eigvals_only=True)[0])
            coeff=np.sum(abs(c[1:,0])**2/np.diag(D).real)
            eq('one replacement coefficient',coeff,eta)
            for x in [1.,.25+1j,.12+4j,-.5+2j]:
                J=c+2*x*g
                Y=expm(-1j*s*(J-J[0,0]*np.eye(len(J))))
                ck('exterior contraction',norm(Y,2),1.)
                if x.imag<=1:
                    f=np.exp(1j*s*J[0,0])*np.linalg.det(prop(x)[:k,:k])
                    eq('minor equals exterior matrix element',f,Y[0,0],1e-6)
            y=1.e4
            J=c+2j*y*g
            f=expm(-1j*s*(J-J[0,0]*np.eye(len(J))))[0,0]
            ck('scaled imaginary infinity',abs(-2*y*log(abs(f))-s*eta),.001*(1+s*eta))
def trace_fsum():
    for rep in range(400):
        n=12
        v=np.linspace(-1.1,1.1,n)
        V=np.diag(v)
        A=random_hermitian(n)
        s=rng.uniform(-.3,.3)
        def values(x):
            return eigh(A+2*x*V+x*x*np.eye(n))
        a,U=values(s)
        i=rng.integers(1,n)
        r=U.conj().T@V@U
        S=np.sum(abs(r[:i,i:])**2/(a[i:][None,:]-a[:i,None]))
        def derivative(x):
            b,W=values(x)
            return 2*(np.sum(abs(W[:,:i])**2*(v+x)[:,None]))
        h=2.e-6
        eq('pressure second derivative',(derivative(s+h)-derivative(s-h))/(2*h),2*i-8*S,1.e-7)
        t=10**rng.uniform(-2,.6)
        D=np.abs(a[:,None]-a[None,:])
        m=np.sum(abs(r)**2*(D>=2*t))
        avg=np.sum(abs(r)**2*2*(1-np.sinc(D/(t*pi))))
        ck('long-time average velocity tail',m,avg)
        B=10**rng.uniform(-2,0)*A
        f=np.diag(v**2)+B
        z,R=eigh(f)
        E=rng.uniform(.1,.8)
        dist=np.abs(v*v-E)
        pk=np.sum(abs(R[:,z<E])**2,axis=1)
        ck('free diagonal mismatch',np.max(abs(pk-(v*v<E))-np.minimum(1.,norm(B,2)**2/dist**2)),1.e-11)
def budgets():
    for dim in [1,2,3]:
        e=2.**-11; K=2.; a=.5
        discrepancy=(K+a)*(8*e+64*K**dim*e*e)
        c=.25*(2*a*(.25-e)**(dim/2)-2*discrepancy)
        ck('broad interval lower pressure',.02 if dim==3 else .05,c)
        ck('broad bound',pi*K**(dim+1)/(2*c),1300 if dim==3 else 252)
    K=1.45; a=.45; e=1/96.
    ck('separable Schur constant',1./((K-a)**2-.85-e),8.)
    q=(8*sqrt(.85)+32/3*sqrt(e))/pi
    ck('velocity-weighted endpoint',q,2.75)
    x=np.linspace(.17,.83,500000)
    first=x-.08
    second=K*(np.sqrt(1.-x-2*e)-4*e/.9)
    g1=K*(np.sqrt(x-e)-4*e/.9)
    g2=x-e-(2*2.75/.9)*e
    ck('separable pressure 1',np.max(first/g1))
    ck('separable pressure 2',np.max(first/g2))
    ck('complementary energies in range',max(.15/(.17-e),(.83+e)/.85))
    f=np.where(x<=.7,first,.48)
    ck('separable complementary pressure',np.max(f/second))
    F=.53*(.435-.08)+.13*.48
    ck('integrated pressure',.25,F)
    ck('separable power constant',pi*K**3/(2*.225*.25),88.)
    for r in np.linspace(.00,1.,101):
        e1=e*r
        e2=e-e1
        ck('two widths add',88*(e1+e2)*e+8*(e1**2+e2**2),96*e**2)
    ck('separable relative width at endpoint',2*96/(1-1/96),195)
    ck('remaining contrasts trivial',2*96/(1-1/96),195)
if __name__=='__main__':
    finite()
    trace_fsum()
    budgets()
    for k,(n,v) in sorted(stats.items()):
        print(f'{k:50s} n={n:6d} max ratio {v:.7g}')
    print('PASS')
