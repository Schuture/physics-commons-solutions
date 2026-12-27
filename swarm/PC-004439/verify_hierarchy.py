#!/usr/bin/env python3
"""Floating-point sanity checks of the weak-bond proof. No simulated asymptotic claims."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import pi, log
from functools import reduce
import itertools
import numpy as np
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from numpy.linalg import norm

seed=443911
rng=np.random.default_rng(seed)
Id=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
def tensor(ops):
    return reduce(np.kron, ops)
def configs(n):
    return np.array(list(itertools.product((1,-1),repeat=n)))
def kick(a):
    return np.cos(a)*Id-1j*np.sin(a)*X
def bare(h,j):
    s=configs(len(h))
    return np.exp(-1j*(s@h+(s[:,1:]*s[:,:-1])@j))
def unitary(h,j,g):
    return tensor(map(kick,g))*bare(h,j)
def eigen(u):
    d,v=schur(u,output='complex')
    return np.diag(d),v
def discr(z):
    return np.prod((z[:,None]-z)[np.triu_indices(len(z),1)]**2)
def gap(z):
    return np.min(np.abs(z[:,None]-z)+4*np.eye(len(z)))
def tr2(a):
    return np.vdot(a,a).real/len(a)
def filter_loss(z,n):
    if n==1: return np.zeros_like(z.real)
    x=np.angle(z)
    return 1-np.cos((n-1)*x/2)*np.sinc(n*x/(2*pi))/np.sinc(x/(2*pi))

def leading():
    # Recover a Fourier coefficient of the discriminant along an integer direction
    # by a one-dimensional trapezoidal sum (no frequencies high enough to alias).
    for n in (1,2,3):
        D=2**n
        g=rng.uniform(.05,.36,n)
        k=tensor(map(kick,g))
        j=rng.uniform(-1,1,n-1)
        d=bare(np.zeros(n),j)
        s=configs(n)
        piv=np.prod(np.cos(g)[None,:]**s,axis=1)
        prefix=np.cumprod(d*piv)[:-1]
        expected=np.prod(prefix**2)
        err=max(abs(prefix[m-1]-np.linalg.det((k*d)[:m,:m])) for m in range(1,D))
        assert err<1e-11
        assert abs(expected)>=min(np.cos(g))**(n*D*(D-1))
        dirs=2**np.arange(n-1,-1,-1)
        weights=s@dirs
        f=2*sum(np.cumsum(weights)[:-1])
        m=2*D*(D-1)*max(abs(weights))+1
        t=np.arange(m)*2*pi/m
        disc=np.array([discr(np.linalg.eigvals((k*d)*np.exp(1j*x*weights))) for x in t])
        found=(disc*np.exp(-1j*f*t)).mean()
        print("prefix/discriminant",n,"freq",f,"prefix_err %.2e coeff_err %.2e"%(err,abs(found-expected)))
        assert abs(found-expected)<1e-8
        # General extension uses independent additional bond angles.
        if n==2:
            phi=np.linspace(-pi,pi,4*D*(D-1)+1)[:-1]
            R=tensor([X,Z])
            levels=[np.linalg.eigvals((np.cos(x)*np.eye(D)-1j*np.sin(x)*R)@k*d) for x in phi]
            co=np.fft.fft([discr(z) for z in levels])/len(phi)
            rem=max(abs(co)[D*(D-1)+1:-D*(D-1)])
            print("extra gate Fourier leakage %.2e"%rem)
            assert rem<1e-9
    for n in (1,2,3,4,5,6):
        D=2**n
        h=rng.normal(size=n)
        j=rng.uniform(-1,1,n-1)
        g=rng.uniform(0,.2,n)
        u=unitary(h,j,g)
        z,v=eigen(u)
        a=np.diag(configs(n)[:,n//2])
        t=abs(np.trace(u@a)/D)
        q=np.sqrt(np.mean(np.abs(np.diag(v.conj().T@a@v))**2))
        assert t<=q+2e-14
        # Log version of |disc| <= 2^(D(D-1)-2) gap^2.
        d=2*np.log(abs((z[:,None]-z)[np.triu_indices(D,1)])).sum()
        assert d<=(D*(D-1)-2)*log(2)+2*log(gap(z))+1e-10
    print("trace / diagonal projection %.5f, log-disc upper slack %.3f"%(t/q,(D*(D-1)-2)*log(2)+2*log(gap(z))-d))

def polycheck():
    # Arc interpolation for full and shrinking supports, using extremal-type
    # high multiplicity roots. Scale out the length to avoid underflow.
    maxratio=0
    for degree in (1,2,4,8,14):
        for length in [2.7,1.,.03,1e-11]:
            x=np.linspace(-.5,.5,4097)
            p=(2*np.sin(x*length/2)/length)**degree
            for y in [.03,.11,.23,.4]:
                level=y**degree
                good=abs(p)<=level
                mass=max(0,(good.sum()-1)/4096)
                bound=8*pi*(degree+1)*(level/abs(p[-1]))**(1/degree)
                maxratio=max(maxratio,mass/bound)
                assert mass<=bound
            # Direct Lagrange bound from points on a full short interval.
            nodes=np.linspace(-.3,.2,degree+1)
            u=lambda v: np.expm1(1j*length*v)/length
            for a in nodes:
                rest=nodes[nodes!=a]
                assert min(abs(u(a)-u(rest)))>=(2/pi)*min(abs(a-rest))-1e-12
                assert abs(np.prod((u(.5)-u(rest))/(u(a)-u(rest)))) <= (pi*(degree+1)/.5)**degree
    print("Remez grid maximum observed fraction / upper bound %.5f"%maxratio)
    for R in [20,50,100,500,5000]:
        # Assume per-site one extra angle, |cos|>=1/2. Bound log probability
        # at fixed n=R from the proof with an illustrative prefactor 500.
        m=2*R
        # rounded upwards using 4^R instead of D(D-1) in prefactor and denominator
        logpr=log(500*m)+R*log(4)+log(3)-(2*(R+1)**3-(1+R)*log(2))/(2*m)
        assert logpr<=-R
        # For A=exp(-exp(Y)), tail P(Y>y)=y^-alpha (y>=1)
        cut=log(4)+3*log(2*R+1)+2*R*log(4)
        assert cut<=6*R
        for alpha in (.15,.4,.8):
            prob=cut**(-alpha)
            assert (1-prob)**(R//2)<=np.exp(-R**(1-alpha)/18)
        # Monotone exponents allow comparison without forming tiny probabilities.
        assert 4*(2*R+1)**3 >= 2*(2*R+1)**3+2*R
    print("threshold, tail, logarithmic inequalities pass")

def joins():
    largest=np.zeros(5)
    for n in [2,3,4,5,6]:
        D=2**n
        s=configs(n)
        for it in range(8):
            h=rng.uniform(-pi,pi,n)
            g=rng.uniform(.1,.4,n)
            j=rng.uniform(-.7,.7,n-1)
            p=n//2-1
            j[p]=0
            child=unitary(h,j,g)
            z,w=eigen(child)
            d0=gap(z)
            j[p]=rng.uniform(-.1,.1)*d0
            u=unitary(h,j,g)
            d=norm(u-child,2)
            assert d<=abs(j[p])+3e-15
            y,v=eigen(u)
            ii,jj=linear_sum_assignment(abs(y[None,:]-z[:,None]))
            y=y[jj]
            v=v[:,jj]
            v=v*np.exp(-1j*np.angle(np.diag(w.conj().T@v)))
            S=v@w.conj().T
            minsep=gap(y)
            assert d<minsep/4
            shift=max(abs(y-z))
            mixing=norm(v-w,2)
            assert shift<=d+2e-14
            assert mixing<=3*np.sqrt(D)*d/minsep
            op=np.diag(s[:,p])
            a=w.conj().T@op@w
            b=v.conj().T@op@v
            assert norm(a-b,2)<=2*mixing+1e-13
            f=z[:,None]*z.conj()
            ff=y[:,None]*y.conj()
            for N in [3,10,100,100078]:
                T=filter_loss(f,N)
                TT=filter_loss(ff,N)
                diff=abs(T-TT).max()
                assert diff<=4*d/d0+2e-11
                corr=abs(np.sum(abs(a)**2*T-abs(b)**2*TT))/D
                assert corr<=4*d/d0+8*mixing+1e-11
            largest=np.maximum(largest,[d/abs(j[p]),shift/d,mixing*minsep/(3*np.sqrt(D)*d),
                                        diff*d0/(4*d),corr/(4*d/d0+8*mixing)])
    print("join ratio maxima",np.array2string(largest,precision=6))
    # Uniform angular bound using Abel summation; also test near an avoided crossing.
    ratio=0
    for g in [.003,.02,.13]:
        for N in [1,7,172,100012]:
            t=rng.uniform(-pi,pi,4010)
            t[:20]=np.linspace(-g,g,20)
            delta=g*.0001
            def sample(u):
                om=np.arccos(np.cos(g)*np.cos(u))
                return (np.sin(g)/np.sin(om))**2*filter_loss(np.exp(2j*om),N)
            ratio=max(ratio,max(abs(sample(t)-sample(t+delta)))*np.sin(g)/(4*delta))
    print("uniform F_N derivative ratio %.6f"%ratio)
    assert ratio<1
if __name__=="__main__":
    print("seed",seed)
    leading()
    polycheck()
    joins()
