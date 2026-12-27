#!/usr/bin/env python3
"""Small tests for the finite-interval spectral lemma in CLUSTERS.md.
Synthetic clusters can exceed the asymptotic size bound. The purpose is to
probe individual analytical steps, not to verify asymptotic probabilities.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.linalg import expm, schur
from numpy.linalg import norm
from math import pi
from itertools import combinations
from verify_kam import spin_basis

seed=443908
rng=np.random.default_rng(seed)


def torus():
    # For linearly independent integer gradients the joint Haar law is uniform.
    # Check this via exact multiplicities on a small grid coprime to the determinant.
    mod=17
    x=np.indices((mod,)*3).reshape(3,-1)
    count=0
    ratio=0
    _,s=spin_basis(5)
    for trial in range(150):
        K=s[rng.integers(len(s),size=rng.integers(2,10))]
        r=np.linalg.matrix_rank(K-K[0])
        ratio=max(ratio,len(np.unique(K,axis=0))/(2**r))
        A=2*rng.integers(-1,2,size=(3,3))
        if round(np.linalg.det(A))%mod==0:
            continue
        vox=((A@x)%mod).T
        assert len(np.unique(vox,axis=0))==mod**3
        count+=1
    print("full rank grid cases",count,"max cube size / rank bound",ratio)
    assert ratio<=1 and count>30


def test_isolation():
    worst=0
    for s in range(1,9):
        m=2**s
        n=256
        B=1.e4*n**4
        # log radii to avoid underflow
        radii=-np.arange(1,2*m+2)*np.log(B)*3
        for it in range(40):
            y=rng.choice(radii,size=2*m)+rng.uniform(-.8,.8,2*m)*np.log(B)
            blocked=np.any(abs(y[:,None]-radii)<=np.log(B), axis=0)
            worst=max(worst,blocked.sum()-2*m)
            assert not np.all(blocked)
    print("maximum excess of blocked annuli above number of neighbors",worst)


def cluster_stats(n,k,seedcase):
    # All sign choices among the first k spins form a close cluster
    X,s=spin_basis(n)
    h=np.array([.41,.78,1.44,.91,.182])[:n]
    R=5.e-5
    B=1.e4*n**4
    gamma=3.e-9
    h[:k]=rng.uniform(-1,1,k)*R/(20*k*B)
    if seedcase==0:
        h[:k]=0
    g=gamma*rng.uniform(-.45,.45,n)
    J=np.zeros(n-1)
    J[:k]=.03*gamma
    J[k:]=.04
    bare=s@h+(s[:,1:]*s[:,:-1])@J
    kick=expm(-1j*sum(gg*x for gg,x in zip(g,X)))
    labels=[np.arange(0,len(s),2**(n-k))+i for i in range(2)]
    centers=[np.exp(-1j*bare[x[0]]) for x in labels]
    IDS=np.concatenate(labels)
    allpairs=np.triu_indices(len(IDS),1)
    npairs=sum(len(idx)*(len(idx)-1)//2 for idx in labels)
    q=2**k
    for z in range(2000):
        direction=rng.uniform(-1.,1.,n)
        direction/=np.max(abs(direction))
        speeds=s[IDS]@direction
        minspd=np.min(abs((speeds[:,None]-speeds)[allpairs]))
        if minspd>1./(20*q*q):
            break
    assert minspd>1./(20*q*q)
    def data(z):
        e=bare+R*z*(s@direction)
        d=np.exp(-1j*e)
        A=kick*d
        u,P=schur(A,output='complex')
        vals=u.diagonal()
        roots=[]
        order=[]
        for center in centers:
            idx=np.where(abs(vals-center)<50*n*R)[0]
            assert len(idx)==q
            roots.append((vals[idx]-center)/R)
            order.append(idx)
        rows=np.concatenate(order)
        return np.array(roots),vals[rows],P[:,rows],norm(A-np.diag(d),2)
    def coeff(z):
        W= data(z)[0]
        return np.array([np.poly(row) for row in W])
    # Difference and Cauchy derivative of the monic polynomial in the scaled variable
    def numerator(z):
        roots,vals,vecs,err=data(z)
        angles=2*pi*np.arange(24)/24
        circ=.25*np.exp(1j*angles)
        cz=sum(coeff(z+w)/w for w in circ)/len(circ)
        A=[]; P=[]
        for r,row in enumerate(roots):
            a=np.polyval(cz[r],row)
            b=np.polyval(np.polyder(np.poly(row)),row)
            A.extend(a)
            P.extend(b)
        A,P=np.array(A),np.array(P)
        lhs=(np.outer(A,vals*P)-np.outer(vals*P,A))[allpairs]
        # Direct phase velocity comparison for the clearing of denominators
        vel=np.sum((s@direction)[:,None]*abs(vecs)**2,axis=0)
        rhs=1j*np.outer(vals*P,vals*P)[allpairs]*(vel[:,None]-vel)[allpairs]
        deriv_err=max(abs(lhs-rhs))/max(1.,max(abs(rhs)))
        disc=sum(2*np.log(abs((row[:,None]-row)[np.triu_indices(q,1)])).sum()
                 for row in roots)
        logF=disc+2*np.log(np.maximum(1.e-300,abs(lhs))).sum()
        mvel=np.min(abs((vel[:,None]-vel)[allpairs]))
        minw=np.min([np.min(abs((row[:,None]-row)[np.triu_indices(q,1)]))
                     for row in roots])
        return logF,mvel,minw,deriv_err,err
    p0=numerator(0.)
    p1=numerator(1.)
    assert p1[3]<1e-6 and p1[1]>=minspd/2 and p1[2]>=minspd/4
    assert p1[0]>-200*q**3*np.log(n+2)
    assert p0[0]<p1[0]
    sup=0
    for th in np.linspace(0,2*pi,16,endpoint=False):
        rt,vals,w,d=data(9.9*np.exp(1j*th))
        sup=max(sup,np.max(abs(rt))/(50*n),d/(4*n*gamma))
    assert sup<1.
    return [q,npairs,minspd,p1[1],p1[2],p1[0],p0[0],p1[3],sup]


def small_values():
    # Blaschke bounds on an analytic function with prescribed near-real zeros.
    worst=np.zeros(5)
    for _ in range(150):
        k=rng.integers(1,14)
        t=rng.uniform(-2.,0.,k)+1j*rng.uniform(-1.e-3,1.e-3,k)
        x=np.linspace(-2.,0.,1600)[:,None]
        c=rng.uniform(-1,1)+1j*rng.uniform(-1,1)
        q=rng.uniform(1.,40.)
        logmax=7*abs(c)-q
        logzero=np.log(np.abs(t/7)).sum()-q
        A=max(1.,logmax,-logzero)
        b=7*(x-t)/(49-t.conj()*x)
        # H=exp(cx-q), F=H times the Blaschke factors
        logh=(c*x[:,0]-q).real
        logf=logh+np.log(abs(b)).sum(axis=1)
        s=abs(b)*9/abs(x-t)
        worst=np.maximum(worst,[k*np.log(7./5.)/(2*A),
                  np.max(-logh)/(4*A),1./np.min(s),
                  np.max((logh-logf)+np.log(abs(x-t)/9).sum(axis=1)),
                  np.max(-logf)/A])
        # In a separate configuration take a zero very near the real axis
        # and use a point above it so the small-value implication fires.
        t[0]=-.9+1.e-120j
        b=7*(-.9-t)/(49+.9*t.conj())
        A=max(A,q-np.log(abs(t/7)).sum())
        T=-(-.9*c-q).real-np.log(abs(b)).sum()
        if T>10*A:
            assert min(abs(-.9-t))<9*np.exp(-.05*T/A)
    print("Blaschke zero-count, lower-bound and distance ratios,"
          " product log slack, observed -log min/A",worst)
    assert np.max(worst[:3])<1.00001 and worst[3]<1.e-10


if __name__=="__main__":
    print("seed",seed)
    torus()
    test_isolation()
    print("synthetic cluster size, within pairs, bare speed gap, separated speed"
          " gap, normalized gap, log F at separation and at original point,"
          " normalized numerator discrepancy at separation, disk ratios")
    for n,k in ((3,1),(4,1),(4,2),(5,2)):
        print(np.array(cluster_stats(n,k,n%2)))
    small_values()
