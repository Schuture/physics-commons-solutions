#!/usr/bin/env python3
"""Explicit continuum twist bounds. Fraction arithmetic except in the separate stress tests."""
from fractions import Fraction as Q
from math import factorial
import itertools as it
import numpy as np
import scipy.linalg as la

def near_zero(e):
    # e^(-u) <= 10^(-floor(u/2.303)), also 1/(1+u)
    assert e>=0
    return min(1/(1+e),Q(1,10**int(e/Q(2303,1000))))
def power10(q):
    # inclusive integer log10 upper bound, no logarithm evaluation
    k=0
    while q>1:
        q/=10; k+=1
    while q<=Q(1,10):
        q*=10; k-=1
    assert Q(1,10)<q<=1
    return k

def enclosure(A,p,Ns):
    G=4*Q(314,100)/500
    w=Q(16,25);s=Q(3,4);d=Q(1,500)
    V=8;F=1;q=(A-w)/4
    H=16*F+24/(Q(314,100)*q)
    D=108*(1+2*A*H)**3
    B=F*V/(2*d)
    assert B**3<300**4
    x=near_zero(3*s*G*A/4)
    bracket=24*(1+x)/(1-x)**3+2/(1-x)
    lam=p*16*D*300*near_zero(s*G*(A-w-q-Q(A,4)))*bracket
    assert D>10**8 and lam<Q(1,8)
    assert 300*lam/(D*(1-lam))<Q(1,10**6)
    assert Q(1,10**6)**4*2**4<Q(3,100)**3
    b=G*Q(3,56)
    assert Q(4*22,7*500)*w<Q(1,2) # e^(gamma*w)<2
    y=near_zero((G-b)*A)
    shell=52*y*(1+4*y+y*y)/(1-y)**4
    amax=V*(1/(4*d)+F/(4*d)**2)
    print('A p Lambda-upper(floating display), exact test below .125',A,p,float(lam))
    for N in Ns:
        P=A*N
        assert P>=352
        n1=2*(1+8*P*F)**3
        n2=2*(1+14*P*F)**3
        H1=1+n2+2*lam/(p*16*(1-lam))
        bound=(p*N**6*n1*amax*F*B*2*H1*shell*near_zero(b*P))
        exponent=power10(bound)
        assert bound<=Q(10)**exponent
        print('N, P, lower mean count per unit f, g upper power of 10',N,P,p*N**3/16,exponent)
def checks():
    assert sum(Q(2303,1000)**j/factorial(j) for j in range(13))>10
    enclosure(7001,Q(1),[1,2,4,8,16,32,64])
    enclosure(1,Q(1,10**21),[50000,100000,125000,150000,200000,300000,500000])
def stress():
    rng=np.random.default_rng(20261225)
    # Independent checks of the image sum, derivative gauge, sector
    # geometry, deleted matrix and tail estimate on very small systems.
    alpha=.9;s=.75;beta=alpha/(2*(1+s));gamma=4*alpha/s
    y=np.exp(-(gamma-beta))
    shell=52*y*(1+4*y+y*y)/(1-y)**4
    assert shell>sum((24*r*r+2)*(r+1)*y**r for r in range(1,150))
    maxratio=maxrec=maxeval=0
    for N in range(1,11):
        rad=np.arange(N)-N//2
        a=np.array(list(it.product(rad,repeat=3)))
        # Enumerate a cube of possible image differences for each j.
        for _ in range(5000):
            j,m=a[rng.integers(len(a),size=2)]
            u=rng.integers(-2,3,size=3)
            if not u.any():continue
            r=max(abs(m+N*u-j))
            d=max(np.max(abs(m)),np.max(abs(j)))
            assert r>=1 and max(abs(u))<=r+1 and r+2*d>=N
            ratio=np.exp(-gamma*r-2*beta*d+beta*N+(gamma-beta)*r)
            maxratio=max(maxratio,ratio)
    assert maxratio<=1+1e-12
    # One-dimensional periodic pencil with dense Hermitian blocks.
    for N in (2,5,10):
        n=3;theta=.227;rad=np.arange(N)-N//2
        dists=rad[None,:]-rad[:,None]
        R=rng.normal(size=(8,n,n))*.4
        R[0]=R[0]+R[0].T+1.6*np.eye(n)
        def K(t,der=False):
            a=np.zeros((N*n,N*n),complex)
            for u in range(-6,7):
                y=dists+u*N
                for i in range(-7,8):
                    a+=np.kron(y==i,R[abs(i)] if i>=0 else R[abs(i)].T)*np.exp(
                        2j*np.pi*t*u)*(2j*np.pi*u if der else 1)
            return a
        k=K(theta)
        kp=K(theta,True)
        assert la.norm(k-k.T.conj())<1.e-12
        assert la.norm(kp-(K(theta+1e-6)-K(theta-1e-6))/2e-6)<1e-7
        i=N//2
        tag=np.arange(n)+n*i
        B=np.delete(np.arange(N*n),tag)
        h=np.repeat(1/rng.uniform(.25,1,N-1),n)
        Z=la.inv(np.diag(h)-k[np.ix_(B,B)])
        link=k[np.ix_(B,tag)]
        L=k[np.ix_(tag,tag)]+link.T.conj()@Z@link
        vals,U=la.eigh(L)
        for v,x in zip(vals,U.T):
            a=np.zeros(N*n,complex);a[tag]=x;a[B]=Z@link@x
            a/=la.norm(a)
            H=np.full(N*n,v);H[B]=h
            den=la.norm(k@a)
            maxeval=max(maxeval,la.norm(k@a-H*a)/den)
            # A sitewise gauge derivative adds a commutator of zero expectation.
            g=np.repeat(2j*np.pi*rad/N,n)
            assert abs(a.conj()@((g[:,None]-g[None,:])*k)@a)<1e-10
            for j in range(N):
                if i==j:continue
                J=np.arange(n)+n*j
                z=k[np.ix_(J,B)].copy()
                z[:,np.isin(B,J)]=0
                W=k[np.ix_(J,tag)]+z@Z@link
                Y=v if j==i else H[J][0]
                err=la.norm((Y*np.eye(n)-k[np.ix_(J,J)])@a[J]-W@a[tag])
                maxrec=max(maxrec,err)
    assert maxrec<1e-10 and maxeval<1e-10
    # No independence assumed between q and R.
    u=rng.random(100000);r=1/abs(1/u-1.4)
    q=np.sqrt(r)/1000
    for cutoff in (2.,5.,12.,80.,120.):
        assert np.mean(r>cutoff)<=2/cutoff
        assert np.mean(np.minimum(1.,q*r))<=(cutoff**s)*np.mean(q**s)+2/cutoff
    print('numerical max geometry ratio, deleted residual and full relative residual',
          *map(float,(maxratio,maxrec,maxeval)))

def occupied():
    gamma=Q(4*314,100*500)
    delta=Q(1,10**55)
    m=7001
    y=near_zero(gamma)
    # r=m+j <=m(1+j), sum of all image blocks beyond m-1
    rb=4000*26*m*m*near_zero(m*gamma)*(1+y)/(1-y)**3
    assert rb<delta
    assert gamma*Q(3,56)-Q(12,500000)>Q(2303,1000)*Q(57,100000)
    assert 220+Q(57,100000)*(10**9-500000)==569935
    p=Q(1,10**21)
    P=10**9
    M=p*P**3
    assert M==10**6
    rem=(2*m-1)**3*p*M
    assert rem/10000<Q(28,10**8)
    assert M*Q(1,100)**2/2==50
    rho=Q(6,1000)/8-2*delta
    for n,k in ((64**3,98),(980000,367)):
        lb=n*rho
        assert lb/2>k and lb/8>24
        print('isolated, strict lower bound on binomial mean, threshold',
              n,str(int(lb*100)/100),k)
    # exp(-24)<4*10^-11 by Taylor, exp(-50) still smaller
    assert sum(Q(24)**j/factorial(j) for j in range(60))>Q(10**11,4)
    assert Q(11,10**11)+Q(4,10**11)<Q(2,10**10)
    print('isolated row bound below 1e-55, and simultaneous-probability tests passed')

def index_stress():
    # Matrix version of fG identity, rate of the largest reciprocal,
    # plus the two-endpoint inertia comparison for isolated sites.
    rng=np.random.default_rng(380336)
    count=0;slack=np.inf
    for _ in range(320):
        n=15; a=.41; b=.59; V=8
        stable=rng.uniform(.65,1.3,n)
        h=np.diag(stable)
        w=np.diag(rng.uniform(.5,1,n))
        u=rng.normal(size=(n,n));u*=np.sqrt(V)/la.norm(u@la.inv(la.sqrtm(w)),2)
        def K(f):
            G=la.inv(h-f*w)
            k=f*u@G@u.T
            der=u@(G+f*G@w@G)@u.T
            assert la.eigvalsh(der-k/f-k@k/(V*f))[0]>-1e-10
            return k
        v1=la.eigvalsh(K(a))[-1];v2=la.eigvalsh(K(b))[-1]
        slack=min(slack,1/v1-1/v2-(b-a)/(V*b))
        assert slack>-1e-10
        # Three individual blocks, one interacting group.
        eta=1/rng.uniform(.05,1,n)
        labels=np.r_[np.arange(3),np.full(n-3,3)]
        base=rng.uniform(.8,2.5,n)
        site=np.diag(base)
        X=rng.normal(size=(n,n));X+=X.T.copy()
        site+=X*(labels[:,None]==labels[None,:])*.2
        x=.01
        E0=site-np.diag(eta)+x*X/la.norm(X,2)
        T=(rng.normal(size=(n,n)))
        E1=b/a*site+T.T@T*.01-np.diag(eta)
        E1+=x*(T+T.T)/la.norm(T+T.T,2)
        cert=((np.diag(site)[:3]+x<eta[:3])&
              (b/a*np.diag(site)[:3]-x>eta[:3])).sum()
        assert (la.eigvalsh(E1)>0).sum()-(la.eigvalsh(E0)>=0).sum()>=cert
        count+=cert
    print('smallest reciprocal rate slack, isolated crossings in inertia tests',
          float(slack),int(count))

if __name__=='__main__':
    checks()
    occupied()
    stress()
    index_stress()
