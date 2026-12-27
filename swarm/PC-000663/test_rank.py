"""Cubic estimator for conserved spin combinations and rare memory events."""
from itertools import product
from math import sqrt,log
import numpy as np
from scipy.linalg import eigh
from scipy.special import comb
import sympy as sp
from test_chain import spins,hamiltonian,norm

def estimator(P):
    n=len(P); q=round(np.trace(P))
    Q=np.eye(n)-P
    p=np.maximum(0.,np.diag(P))
    s=np.maximum(0.,1-p)
    t=1./(1.-3.*p+8.*p**2)
    l=t@Q**3
    z=spins(n)
    y=z@Q
    m=-.5*(y**3)@t
    linear=-.5*(Q@(3*t*s)-2*l)
    f=m+y@(np.ones(n)-linear)
    err=z.sum(axis=1)-f
    lin=z.T@err/len(z)
    assert np.linalg.norm(lin-P@(np.ones(n)-l))<1.e-10
    T=np.einsum('i,ij,ik,il->jkl',t,Q,Q,Q)
    distinct=T.copy()
    for i in range(n):
        distinct[i,i,:]=0.; distinct[i,:,i]=0.; distinct[:,i,i]=0.
    A=t@l
    T2=t[:,None]*(Q**2)
    M=np.diag((T2.T@Q)@T2)
    B=sum(M)
    assert abs((T**2).sum()-A)<1.e-10
    assert np.max(l*l-M*s)<2.e-11
    D=(distinct**2).sum()
    assert abs(D-(A-3*B+2*l@l))<1.e-9
    actual=err@err/len(err)
    assert abs(actual-(lin@lin+1.5*D))<1.e-9
    beta=np.sqrt(p[:,None]*p[None,:])
    rho=abs(P)/np.where(beta>1.e-10,beta,np.inf)
    assert np.max(rho)<=1.+1.e-10
    m2=1.5*np.sum(((t*t*p)[:,None])*(P**2)*(1-rho))
    upper=(6*p*p)@t-m2
    upper1=sum(1.+(3*t-2)**2*s/(2*(1+8*p)))-1.5*A
    assert actual<=upper1+1.e-9 and upper1<=upper+1.e-9 and upper<=2.25*q+1.e-9
    h=6*p*t-2.25
    R=rho*rho*p[:,None]
    score=(R*(h[:,None]-1.5*(t*t)[:,None]*np.maximum(0.,p[:,None])*(1-rho))).sum(axis=0)
    assert max(score)<=1.e-9 and abs(p@score-upper+2.25*q)<1.e-9
    return f,actual

def rng_check():
    rng=np.random.default_rng(5110)
    largest=0.
    for n in range(1,11):
        for q in range(1,n+1):
            for k in range(4):
                V=np.linalg.qr(rng.normal(size=(n,q)))[0]
                P=V@V.T
                f,a=estimator(P)
                largest=max(largest,a/q)
    for q in (1,2,3):
        f,a=estimator(np.kron(np.eye(q),np.ones((3,3))/3.))
        assert abs(a-2.25*q)<1.e-11
    print("cubic estimator, random max MSE/rank %.8g, equal triples attain 9/4"%largest)

def scalar():
    p=sp.symbols('p')
    d=8*p**2-3*p+1
    a=sp.Rational(9,32)
    h=6*p/d-sp.Rational(9,4)
    assert sp.factor(p*h-a*(p-sp.Rational(1,3))+3*(3*p-1)**2*(24*p-1)/(32*d))==0
    f=71*d*d-192*p*d+24*(p-sp.Rational(3,10))
    assert f.diff(p,2).subs(p,sp.solve(f.diff(p,3),p)[0])==sp.Rational(47399,71)>600
    assert sp.factor(1+(3/d-2)**2*(1-p)/(2*(1+8*p))-sp.Rational(3,2)*(1-p)*(1-2*p)/d**2-6*p*p/d)==0
    assert f.subs(p,sp.Rational(1,3))==sp.Rational(4,405)
    assert f.diff(p).subs(p,sp.Rational(1,3))==sp.Rational(-40,27)
    assert 4./405-(40/27)**2/1200>0
    assert 6./(4*sqrt(2.)-3.)-2.25<1./120
    assert float(h.subs(p,.39))<-.014
    assert -.014*.39+.61/120<0
    assert -.22/32+.78/120<0
    p=np.linspace(.001,1,1000)
    t=1./(8*p*p-3*p+1)
    for z in np.linspace(0.,1.,302):
        r=z*z*p
        H=6*p*t-2.25-1.5*t*t*p*(1-z)
        assert np.max(np.where(r<=.3,H,-1))<=-1./32.
        assert np.max(np.where(r>=.3,r*H-9./32.*(r-1./3.),-1.))<2.e-13
    print("scalar majorants on 302000 pairs and exact polynomial identities passed")

def physical():
    rng=np.random.default_rng(4040)
    for n in range(3,9):
        x=spins(n)
        h=(2.**np.arange(n))*200.
        h[:2]=220+np.array([.12,-.21])
        if n>=6: h[-2:]=50000+np.array([-.3,.2])
        H,E0,_=hamiltonian(h)
        g=90.; v=np.array(list(product((-1,0,1),repeat=n)))
        v=v[(v.sum(axis=1)==0)&(abs(v@h)<=g)]
        for target in [0,n//2]:
            u=np.delete(v,target,axis=1)
            P=np.linalg.pinv(u)@u
            f,a=estimator(P)
            i=np.ravel_multi_index(tuple(((1-np.delete(x,target,axis=1))//2).T),(2,)*(n-1))
            X=x.sum(axis=1)-f[i]
            assert abs(np.mean(X*x[:,target])-1.)<1.e-10
            assert abs(np.mean(X**2)-(1.+a))<1.e-10
            E,U=eigh(H)
            Y=U.T@(U*X[:,None])
            z=(U*U).T@x[:,target]
            err=np.sqrt(np.mean(X**2)-np.mean(np.diag(Y)**2))
            assert err<=4*n/g*max(abs(X))+1.e-9
            assert np.mean(z*z)+1.e-11>=max(0,1.-err)**2/(1+2.25*np.trace(P))
    print("physical affine classes and pinched overlap checks passed")

def fiber():
    # Explicit combinatorial rank examples with one tagged free bit.
    # Observe contrasts on k disjoint triples and total spin.
    def binlaw(n):
        x=np.arange(n+1)
        return 2*x-n, comb(n,x)*2.**(-float(n))
    for q in [2,5,10,50,100,300]:
        r=int(np.ceil(10.*log(q+2)))
        vals,p=binlaw(r)
        counts=np.arange(q+1)
        law=comb(q,counts)*(.25**counts)*(.75**(q-counts))
        mass=0.
        for k,w in enumerate(law):
            u,b=binlaw(k)
            den=np.zeros(2*(r+3*k)+1); num=den.copy()
            for v,a in zip(vals,p):
                ids=v+3*u+r+3*k
                den[ids]+=a*b
                num[ids]+=v*a*b/r
            mask=den>0.
            mass+=w*np.sum((num[mask]/den[mask])**2*den[mask])
        assert mass>=1./(1.+2.25*(q+r-1))-1.e-13
        print("triple fibers k",q,"free",r,"rank times memory %.8g"%(mass*(q+r-1)))

if __name__=='__main__':
    rng_check()
    scalar()
    physical()
    fiber()
