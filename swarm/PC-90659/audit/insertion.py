"""Regression tests for the signed-shell proof. All quadratures are numerical.
Run under OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1.
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import spence
from functools import lru_cache
import sympy as sp

pi = math.pi
rng = np.random.default_rng(617_90659)

def analytic_checks():
    z, lp, lm, s, t, v, w, q = sp.symbols("z lp lm s t v w q")
    def end(x,l):
        h=z+x
        return z/h+l, z*l+h*(l-1), -z*z/h+z*l*l+h*(l*l-2*l+2)
    a,b,c=end(1,lp)
    A,B,C=end(-1,lm)
    j=sp.factor(((a+A)*(b-B)-(c-C)-2*a*A)/4)
    ans=((3*z**3-2*z)*(lp-lm)+2-6*z**2)/(2*(z**2-1))
    print("azimuth-zero-shell primitive",j)
    assert sp.simplify(j-ans)==0
    # v,w iid uniform in [-1,1]. Signed q*s*v has the same law as q*|s|*v.
    y=1-s*s-q*q/4+q*s*v
    x=1-t*t-q*q/4+q*t*w
    d=s-t
    L=q*s*t*(w-v)/d
    N=-q*q/4+q*q*(s*v-t*w)**2/(4*d**2)
    assert sp.factor(d**4+2*d*d*(x+y)+(y-x)**2-4*d*d*(1+L+N))==0
    coeff=sp.factor(sp.integrate(-L/2-N/2+3*L**2/8,(v,-1,1),(w,-1,1))/4)
    print("average second-order perturbation",coeff)
    assert sp.factor(coeff-q*q*(sp.Rational(1,8)+(s*s*t*t/4-(s*s+t*t)/24)/(d*d)))==0

def random_checks():
    n=100000
    s,t=rng.uniform(-1.02,1.02,size=(2,n))
    # Extra points weighted toward the angular diagonal and the shell edges.
    q=10**rng.uniform(-5,-math.log10(128),n)
    sel=np.arange(n)%2==1
    t[sel]=s[sel]+q[sel]*abs(s[sel])*rng.uniform(-40,40,np.sum(sel))
    v,w=rng.uniform(-1,1,size=(2,n))
    y=1-s*s-q*q/4+q*s*v
    x=1-t*t-q*q/4+q*t*w
    d=s-t
    M=abs(s)+abs(t)
    valid=(y>0)&(x>0)
    far=valid&(abs(d)>=16*q*M)
    near=valid&(~far)
    H=q*M/abs(d)
    L=q*s*t*(w-v)/d
    N=-q*q/4+q*q*(s*v-t*w)**2/(4*d*d)
    az=np.zeros(n)
    az[valid]=d[valid]**2/np.sqrt((d**4+2*d*d*(x+y)+(y-x)**2)[valid])
    assert np.all(az[valid]<=1+1e-12)
    assert np.max(abs(L[far])/H[far])<2
    assert np.max(abs(N[far])/(H[far]**2))<0.51
    assert np.max(abs(az[far]-abs(d[far])/2)/(q[far]*M[far]))<3
    assert np.all(az[near]<=abs(d[near])/np.sqrt(2*y[near])+1e-13)
    approx=1-L/2-N/2+3*L**2/8
    err=abs(2*az/abs(d)-approx)
    assert np.all(err[far]<=100*H[far]**3+1e-10)
    # Mean edge discrepancy has cancellation. Check at both edges by symmetry.
    for e in [1/4, 1/20, 1/128, 1/1024]:
        edge=lambda x:(1-(x-e/2)**2)/(2*e*x)
        c=quad(edge,1-e/2,1+e/2)[0]-e/2
        assert abs(c)<=e**2
        t=np.linspace(1-e/2,1+e/2,100)
        assert max(abs(edge(t)-.5+(t-1)/e))<e
    print("shell samples",n,"in support",int(sum(valid)),"far",int(sum(far)),"near",int(sum(near)))
    print("all angular, edge and Taylor error tests passed")

def f(u):
    if u>1e3:
        return 1/(3*u**2)-1/(5*u**4)+1/(7*u**6)
    return 1-u*math.atan(1/u)
def S(u):
    if u>1e3:
        return -1/(15*u**4)+4/(105*u**6)
    return (1-(2+3*u*u)*f(u))/(1+u*u)
def T(u):
    return -quad(lambda t:(t**4*(3*t**2-1)/(t-1j*u)**4).real,0,1,epsabs=2e-13)[0]/24
def integrate(g):
    return quad(g,0,np.inf,epsabs=1e-12,epsrel=1e-12,limit=120)[0]
def quadrature_checks():
    ib=integrate(lambda u:f(u)*S(u))
    exact=-pi*(pi**2-12*math.log(2))/24
    print("frequency integral",format(ib,".15g"),"closed form",format(exact,".15g"))
    assert abs(ib-exact)<5e-12
    alpha=(4/(9*pi))**(1/3)
    print("insertion coefficient Ha",format(-6*alpha/pi**4*ib,".15g"))
    for s,t in [(.1,-.6),(-.021,-.08),(.001,.88),(.5,.50001)]:
        left=integrate(lambda u:abs(s*t)/(u*u+s*s)/(u*u+t*t))
        assert abs(left-pi/2/(abs(s)+abs(t)))<1e-10
    for d,h,k in [(.37, .5, .8),(.001,.65,.65),(1., .2,.55)]:
        av=quad(lambda u:d*d/(d*d+(math.sqrt(h)-math.sqrt(k))**2+
                4*math.sqrt(h*k)*math.sin(u/2)**2),0,pi,epsabs=1e-14,points=[d])[0]/pi
        assert abs(av-d*d/math.sqrt(d**4+2*d*d*(h+k)+(h-k)**2))<1e-11
    def a(u):
        return 2*f(u)-1/(1+u*u)
    I=integrate(lambda u:f(u)*a(u))
    assert abs(I-pi*(1-math.log(2))/6)<1e-12
    print("vertex log^2 coefficient of g log^2(g)", -12*I/(8*pi**4))
    for e in (1.e-2,1.e-4,1.e-6,1.e-8):
        vv=integrate(lambda u:f(u)*a(u)*(-spence(1+1/(e*f(u)))/4))
        assert abs(vv-I*math.log(e)**2/8)<0.6*(1+abs(math.log(e)))
    print("frequency and relative azimuth integrals passed")

@lru_cache(None)
def gl(n):
    return leggauss(n)
def nodes(a,b,n):
    x,w=gl(n)
    return a+(b-a)*(1+x)/2, (b-a)*w/2
def Y(s,q):
    a=np.maximum(0,1-(s+q/2)**2)
    b=np.maximum(0,1-(s-q/2)**2)
    return a,b
def kernel(s,t,q,n):
    """Average the exact azimuthal kernel including fractional shell lengths.
    Analytic integration in transverse radius squared y, GL for w.
    """
    a,b=Y(s,q)
    c,e=Y(abs(t),q)
    r,W=gl(n)
    w=(e[:,None]+c[:,None])/2+(e[:,None]-c[:,None])*r/2
    d=abs(s-t)[:,None]
    v=2*d*np.sqrt(w)
    val=d*d*(np.arcsinh((b+d*d-w)/v)-np.arcsinh((a+d*d-w)/v))
    return (val@W)*(e-c)/(8*q*q*s*abs(t))
def P(q,us,n):
    """Both sign sectors reduce to 0 < t < s. The longitudinal variables
    and the transverse average are integrated independently of frequency."""
    m=1+q/2
    splits=[0,1-q/2,m]
    us=us[:,None]
    ret=np.zeros(len(us))
    ret_v=np.zeros(len(us))
    for l,r in zip(splits,splits[1:]):
        x,ws=nodes(l,r,n)
        for s,weight in zip(x,ws):
            bounds=[0,s]
            if s>1-q/2:
                bounds.append(s-(1-q/2))
            j=q*s
            while j<s:
                bounds.append(j)
                j*=2
            bounds.sort()
            pieces=[nodes(l1,l2,n) for l1,l2 in zip(bounds,bounds[1:])]
            d,w=np.concatenate(pieces,axis=1)
            t=s-d
            F=s/(s-1j*us)**2
            G=t/(t-1j*us)**2
            k1=kernel(s,t,q,n)
            k2=kernel(s,-t,q,n)
            integrand=(F*G).real*k1-(F*G.conj()).real*k2
            ret+=weight*(integrand@w)
            H=-s/(s-1j*us)
            I=-t/(t-1j*us)
            V=-2*((H*I).real*k1/d**2+(H*I.conj()).real*k2/(s+t)**2)
            ret_v+=weight*(V@w)
    return ret,ret_v
def compare():
    us=np.array([.2,.75,1.25])
    exact=np.array([S(u) for u in us])
    slope=np.array([T(u) for u in us])
    print("u",us)
    print("S(u)",exact)
    print("T(u)",slope)
    vertexlog=-(1+us**2/(1+us**2)-2*us*np.arctan(1/us))
    print("vertex coefficient of log(1/q)",vertexlog)
    for n in [24,40]:
        print("order",n,"columns: q, P, (P-S)/q^2 - T log(q), vertex finite part")
        for q in 2.**-np.arange(2,9):
            val,vertex=P(q,us,n)
            delta=(val-exact)/q**2-slope*math.log(q)
            rem=vertex+vertexlog*math.log(q)
            print(f"{q:12.8f}",val,delta,rem)
            assert max(abs(rem))<3
            assert max(abs(delta))<.3
if __name__=="__main__":
    np.set_printoptions(precision=11)
    analytic_checks()
    random_checks()
    quadrature_checks()
    compare()

