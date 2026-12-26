"""Tighter constants in the arithmetic-grid construction.
Log-domain arithmetic avoids underflow at the theorem scales."""
import numpy as np
from numpy.linalg import norm,inv
from test_grid_estimates import setup
from numpy.polynomial.legendre import leggauss

def real_band(F):
    q=F.q
    a,b=F.a,F.b
    n=np.arange(1,F.N+1)
    l=np.sqrt(q/n)
    lo=np.r_[0,np.sqrt(b[:-1])]
    hi=np.sqrt(a)
    assert min((hi-lo)/l)>.04
    assert min((hi[1:]-lo[1:])/l[:-1])>.04
    assert max((np.sqrt(b[1:])-hi[1:])/l[1:])<.55
    p=np.geomspace(.012,20,35)
    z,w=leggauss(144)
    # Poisson integral on real bands. Use angle quadrature at both edges.
    t=np.pi*(z+1)/4
    s=np.sin(t)
    c=np.cos(t)
    value=np.zeros_like(p)
    density_min=100
    for left,right in [*zip(lo,hi),(np.sqrt(b[-1]),np.inf)]:
        if np.isinf(right):
            x=left+(s/c)**2
            dx=np.pi/2*s/c**3
        else:
            x=left+(right-left)*s*s
            dx=(right-left)*np.pi/2*s*c
        den=np.ones_like(x)
        for k in range(F.N):
            den*=abs(x**2-F.c[k])/np.sqrt((x*x-a[k])*(x*x-b[k]))
        value+=2/np.pi*np.sum(w*dx*den*p[:,None]/(p[:,None]**2+x*x),axis=1)
        density_min=min(density_min,min(den))
    err=max(abs(F.pprime(p)-value))
    print("N",F.N,"min real density sampled",density_min,
          "min imaginary-axis derivative",min(F.pprime(p)),"Poisson error",err)
    assert err<2e-6 and density_min>=1-1e-8 and min(F.pprime(p))>1/26
    scale=np.sqrt(q*n)
    C=F.den*scale
    K=np.sqrt(n[None,:]/n[:,None])/(1+abs(n[None,:]-n[:,None]))
    mass=np.sum(abs(F.col),axis=-1)*scale
    print("  column lower, inverse norm, max normalized mass",min(C.sum(axis=0)),norm(inv(C),1),np.max(mass/K))
    assert min(C.sum(axis=0))>.1 and norm(inv(C),1)<10
    assert max(F.D*scale)<4.e5 and np.max(mass/K)<4.e5
    for l in [np.ones(F.N),1/n]:
        Z=3*4.e5*K@abs(inv(C))*l
        assert norm(Z,1)<1.e8*np.log(F.N)*max(l)
        assert norm(Z)<1.e8*norm(l)
def bounds():
    i=np.arange(2,10000)
    left=(np.sqrt(i-.951)-np.sqrt(i-1-.049))*np.sqrt(i)
    right=(np.sqrt(i+.049)-np.sqrt(i-.049))*np.sqrt(i)
    length=(np.sqrt(i-.049)-np.sqrt(i-1+.049))*np.sqrt(i)
    print("bands widths min left, right, interval max",min(left),min(right),max(length))
    assert min(left)>.04 and min(right)>.04 and max(length)<.55
    # global and local height bounds
    c=.08/(.5*.54)
    loc=.08/(.275*.315)
    bad=(26+56*(1+np.log(600)))/600
    assert np.pi/c*np.sqrt(600)<400 and loc-bad>.1
    print("max v/ell bounds in both cases",np.pi/c*np.sqrt(600),np.pi/(loc-bad))
    assert np.pi/26>.1
    assert .1/(np.pi*60)>5e-4
    # improved right inverse for the period differential
    assert (5.e-4*.005)**2/2>1e-12
    assert 2*4.e5*2.e6/.04 <1e14
    assert 1e14*2*1e12<1e27 and 1e27/(2*1e32)<.001
    # concentration bounds
    assert 3*4e5*6*10<1.e8 and 3*4e5*5*10<1.e8
    assert 2e16*1e-18*25<1 and .5*1e12*1e-9-1>210
    assert 50*1e14+2.1*1e16<1e17
    print("magnetic and scalar parameter bounds in log10")
    l10=np.log10
    for v in [.30103,1.,10.,100.,1.e3,1.e6,1.e24]:
        x=v*np.log(10)
        h=1000+x
        B=(400+.61+4*v+l10(h))*np.log(10)
        l=l10(B)
        z=-400-4*v-l10(h) # upper log q
        t=-13+z/6+3*l
        y=66+z/6
        ratio=24+z/6+1.5*l
        err=[-21,-53+z/6+9*l,26+z/6+6*l,-16+z/6+7.5*l]
        print("  log10(1/delta)",v,"B/h",B/h,"log10 y,t,a/alpha",y,t,ratio,"error scales/q",err)
        assert B<5*h and B<950+5*x and max(err[1:])<-22
        assert t<-70 and y<-.5 and ratio<-35
        assert z/3-7+v<-135
        assert 17+1.5*l+.5*z<-150
        assert 59-200-.5*l10(h)<-140
        assert 1.e17*(1.e-21+1.e-22+1.e-50+1.e-80)<1.e-3
        # lower bound in the pure power example
        assert l10(h)-.01*v<=3.
        # scalar corollary
        Bs=(100+.61+2*v+l10(h))*np.log(10)
        assert Bs<5*h and 16-50+.5*l10(Bs/h)<-33
    # Grid lemma smallness and Riccati bounds with N >= 1e100
    B=100*np.log(10)
    sq=np.sqrt(2*10.**(-100))
    print("  log10 grid example smallness",l10(1e20*sq*B**6))
    assert 1.e20*sq*B**6<1.e-14
    assert 1.e5*1.e14 < 1.e17*B/2
    eta=1.e14*sq*np.sqrt(B)
    s0=1.e16*sq*B**1.5
    assert eta/s0<=.010001/B
    assert 50*B*eta+2*s0+eta < 3.e16*sq*B**1.5
    assert 20*eta<1.e16*sq*np.sqrt(B)
    # Bounds on the jets of w from W=w'+w^2
    u0=3.e16*sq*B**1.5
    u1=20*eta+u0**2
    u2=1.e5*eta+2*u0*u1
    u3=1.e5*eta+2*u1*u1+2*u0*u2
    assert max(u0,u1,u2,u3)<1.e17*sq*B**1.5
    print("  bounds on w jets divided by a",np.array([u0,u1,u2,u3])/(1.e17*sq*B**1.5))
    # low frequency power error for N >= 1e400
    print("  polarization appendix residual powers",
          3*16-200+.5*l10(2)+1.5*l10(400*np.log(10))+100,
          34-200+.5*l10(2)+3*l10(400*np.log(10)))
    assert 3*16-200+.5*l10(2)+1.5*l10(400*np.log(10))+100<-45
    assert 34-200+.5*l10(2)+3*l10(400*np.log(10))<-150
if __name__=="__main__":
    for n in [3,8,16,32]:
        real_band(setup(n))
    bounds()

