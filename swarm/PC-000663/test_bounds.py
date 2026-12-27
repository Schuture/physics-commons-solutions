"""Finite checks for analytic estimates. Inputs generated here, no downloaded data."""
from fractions import Fraction as F
from itertools import product, combinations
from math import pi, log, log2, exp
import numpy as np
from scipy.integrate import quad

def exponents():
    # Quantities below are powers of W. Also check #1916 directly.
    a,q,b,u=map(F,[".001",".43",".13",".017"])
    v=q-2*a-10*u
    c=b+4*u
    assert v-c>F(".05")
    assert u-10*a/F(".69")>F(".002")
    assert log(2)>.69
    ratios=[1-2*a-2*q,b-2*a,q-2*b-5*a,q-b-2*a]
    assert min(ratios)>F(".12")
    print("initial residual, inverse, Newton margin",*(float(x) for x in (v,c,v-c)))
    print("excess exponents after W^-1",*(float(r) for r in ratios))
    # At an enormous log W, iterate in logs. Test the ceiling for the scale.
    for X in (1.e5,1.4e5,3.e5):
        K=int(np.ceil(float(a)*X/log(2)))
        assert float(u)*X-10*K>.002*X
        val=-float(v)*X + 250.
        for _ in range(K): val=2*val+float(c)*X+250.
        assert val<-.05*X*exp(float(a)*X)
    d,r,bb,p,mm,nn=[F(z) for z in (".36",".001",".08",".12",".0022",".0014")]
    assert 2*p+bb<d and p*r/4>F(".00001")
    assert min(2*(1-mm-d),1+bb-mm)>F("1.07")
    assert min(1+d-mm-2*nn,1-mm-d-2*nn+4*p)>F("1.11")
    print("old Schur, probability, cross-term, commutator margins passed")

def filters():
    g=np.random.default_rng(1916663)
    w=g.choice([-1.,1.],40000)*np.exp(g.uniform(0,5,40000))
    x=w+g.choice([-1.,1.],len(w))*np.exp(g.uniform(-12,7,len(w)))
    T=np.exp(g.uniform(-15,20,len(w)))
    sinc=lambda u:np.sinc(u/np.pi)
    rr=np.abs(sinc(T*w)-sinc(T*x))/(4*np.abs(x-w))
    assert np.max(rr)<1
    assert np.min(1-sinc(T*x))>=-1e-12
    assert np.max(1-sinc(T*x))<2
    assert np.max(np.abs(sinc(T*x)-np.cos(T*x)))<2
    assert np.max(1-sinc(T*x)-np.abs(T*x))<1.e-14
    print("filter max ratio to Lipschitz bound %.7g"%np.max(rr))
    for W in (2.,8.,75.,400.):
        density=lambda z:max(2*W-abs(z),0.)/(4*W**2)
        val=2*quad(lambda x:density(x)/(1+x*x),0,2*W,epsabs=1.e-14)[0]
        exact=np.arctan(2*W)/W-np.log(1+4*W**2)/(4*W**2)
        assert abs(val-exact)<1.e-12
        for shift in (-1.,-.5,0.,.5,1.):
            y=np.linspace(-4*W,4*W,1024)
            err=1/(2*W)-np.maximum(2*W-np.abs(y-shift),0)/(4*W**2)
            assert (err>=-1.e-15).all()
            assert (err<=np.minimum((np.abs(y)+1)/(4*W**2),.5/W)+1.e-15).all()
            for t in [.05,1.,7.]:
                obs=lambda u:(1-sinc(t*np.sqrt(1+u*u)))/(1+u*u)
                res=quad(lambda z:density(z)*obs(z+shift),-2*W,2*W,
                          points=[0.,-shift,*np.arange(-2*W,2*W,2*pi/t)],limit=4096,epsabs=5.e-11)[0]
                assert abs(res-pi/(2*W))<1/(W*t)+4*log(2*W)/(W*W)
    print("triangular density, shifted line shape and plateau bound passed")
    assert abs(quad(lambda x:(1+x*x)**-1.5,-np.inf,np.inf)[0]-2)<1.e-12

def union():
    # L=4. All distinct 1- and 2-site ternary directions, up to sign.
    v=np.array([s for s in product([-1,0,1],repeat=4) if any(s)
                and s[np.flatnonzero(s)[0]]==1
                and np.ptp(np.flatnonzero(s))<=1])
    for x,y in combinations(v,2):
        assert max(abs(x[i]*y[j]-x[j]*y[i]) for i,j in combinations(range(4),2))>=1
    g=np.random.default_rng(121)
    samples=200000; W=1000.; D=10.
    h=g.uniform(-W,W,size=(samples,4)); vals=np.abs(h@v.T)
    m=np.min(vals,axis=1)
    n2=np.count_nonzero((vals<=D).sum(axis=1)>1)
    p=n2/samples
    assert p<len(v)**2*(D/W)**2
    avg=np.mean(np.maximum(m,D)**-2)
    assert avg<2*len(v)/(D*W)
    print("short ternary events prob %.5g versus %.5g, inverse gap mean %.5g versus %.5g"%
          (p,len(v)**2*(D/W)**2,avg,2*len(v)/(D*W)))
    # A disconnected surviving section. Test a small perturbed monotone gap
    # across the holes and the resulting small-interval diameter.
    h=np.linspace(-4,4,20001)
    keep=np.abs(np.sin(9*h))>.2
    f=h+.04*np.sin(4*h)+.17
    a=.47; allowed=h[keep&(abs(f)<a)]
    assert np.ptp(allowed)<=4*a
    assert np.all(np.diff(f[keep])>=.5*np.diff(h[keep]))
    print("disconnected coordinate section diameter %.5g versus %.5g"%(np.ptp(allowed),4*a))

def commutator():
    from test_chain import spins
    n=4; N=2**n
    s=spins(n)
    g=np.random.default_rng(22663)
    def term():
        i=int(g.integers(n)); j=int(g.integers(i,n))
        ind=g.integers(2**(j-i+1))
        flip=ind << (n-1-j)
        table=g.normal(size=2**(j-i+1))
        vals=table[(np.arange(N)>>(n-1-j))%(2**(j-i+1))]
        mat=np.zeros((N,N)); mat[np.arange(N)^flip,np.arange(N)]=vals
        return i,j,np.max(abs(vals)),mat
    for _ in range(350):
        i,j,a,A=term(); k,l,c,B=term()
        V=A@B-B@A
        if i>l or k>j:
            assert (V==0).all()
        else:
            r=max(j,l)-min(i,k)
            assert np.max(np.abs(V))*exp(.9*r)<=2*a*c*exp(.9*((j-i)+(l-k)))+1.e-10
    print("weighted commutator support and norm passed")
if __name__=="__main__":
    exponents()
    filters()
    union()
    commutator()
