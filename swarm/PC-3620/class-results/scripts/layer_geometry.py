"""Numerical tests for the transverse two-circle integral and longitudinal comparison."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

def phi(x,y,Q):
    return .5*Q**2*(x+y)-.25*Q**4-.25*(x-y)**2

def arcsine(L,a,b):
    # average (with denominator L) of 2/sqrt((x-a)(b-x)) on [a,b] intersect [-L,L].
    if b<=-L or a>=L or a>=b: return 0.
    # atan parametrization stable near endpoints
    def f(u):
        if u<=a:return 0.
        if u>=b:return np.pi
        return 2*np.arctan2(np.sqrt(u-a),np.sqrt(b-u))
    return 2*(f(L)-f(-L))/L

def kernels(rng):
    rat=np.zeros(3)
    ar=np.r_[np.geomspace(1.e-8,120.,50),[.95,1.0,1.01,2.,3.]]
    ar=np.r_[-ar,0,ar]
    for a in ar:
        for b in ar:
            rat[0]=max(rat[0],arcsine(1,a,b)*np.sqrt((1+abs(a))*(1+abs(b)))/20)
    # Regularized reciprocal linear factor (complex roots can be bounded
    # directly by their real part if their magnitude is small).
    for _ in range(600):
        t=10**rng.uniform(-8,-1)
        R=10**rng.uniform(np.log10(t),np.log10(16))
        a=rng.uniform(-1,1)*10**rng.uniform(-8,1)
        h=t*t/128
        def prim(x):return np.sign(x)*np.log1p(abs(x)/h)
        av=(prim(R-a)-prim(-R-a))/R
        rat[1]=max(rat[1],av*(R+abs(a))/(6*np.log(1+16/h)))
        z=rng.uniform(-R,R)
        y=rng.uniform(-3.5,1.5)
        x=rng.uniform(-3.5,1.5)
        Q=rng.uniform(0,4)
        u,v=[abs(z+y-x-Q**2+s*2*Q*np.emath.sqrt(x)) for s in (-1,1)]
        rat[2]=max(rat[2],(u+h)*(v+h)/(t*t+u*v))
    print('interval arcsine, linear factor, product smoothing ratios',rat)
    assert max(rat)<=1+1.e-10

def rectangle(Q,x,y,L,R):
    # Change variable b+y=z^2 in the integral, analytic in a.
    lo=np.sqrt(max(0.,y-R))
    hi=np.sqrt(max(0.,y+R))
    if not lo<hi:return 0.
    pts=sorted(set([lo,hi]+[z for s in (1,-1) for h in (x-L,x+L) if h>=0
                           for z in (Q+s*np.sqrt(h),-Q+s*np.sqrt(h)) if lo<z<hi]))
    def val(z):
        return 2*z*arcsine(L,(z-Q)**2-x,(z+Q)**2-x)/R
    total=0.
    for a,b in zip(pts,pts[1:]):
        # smooth endpoints
        def integrand(th):
            return .5*(b-a)*np.sin(th)*val(.5*(a+b)+.5*(a-b)*np.cos(th))
        total+=quad(integrand,0,np.pi,epsabs=3.e-9,epsrel=3.e-8)[0]
    return total

def trans(rng):
    ratios=np.zeros(5)
    for j in range(400):
        t=10**rng.uniform(-6,-1.51)
        L=min(16,t*2**rng.integers(0,1+int(np.log2(16/t))))
        R=min(16,t*2**rng.integers(0,1+int(np.log2(16/t))))
        if j<70:L=R=t
        Q=10**rng.uniform(-4.,.59)
        x,y=rng.uniform(-3.5,1.5,2)
        if j%2==0:x=1.
        if j%3==0:y=(Q-1)**2+rng.uniform(-t,t)
        if j%5==0:x,y=1.,1.
        if j%7==0:Q=2.
        if j%11==0:x,y,Q=1.,0.,1.
        if j%13==0:x,y,Q=0.,0.,t
        if abs(y)>3.5:continue
        av=rectangle(Q,x,y,L,R)
        ll=np.log(1+2048/t**2)
        p=abs(phi(x,y,Q))
        ratios=np.maximum(ratios,[av*t/40,av*Q*np.sqrt(t)/12,av*np.sqrt(p)/(60*ll),
                av*np.sqrt(p+Q**2*t+t**2)/(80*ll), (np.ceil(np.log2(8/t))+1)/ll])
    print('rectangle estimates t^-1, tangency, away, combined, #scales',ratios)
    assert max(ratios)<=1.00001
    # Direct tensor quadrature on |p|, |p+Q|<=2; sample moderate t.
    val,weight=roots_legendre(960)
    n=val+1
    theta=np.pi*(val+1)
    mx=0.
    for Q,x,y,t in [(2,1,1,.02),(1,1,0,.01),(.0001,.52,.52,.024),(.9,.3,.2,.02),(1.4,.8,.1,.01)]:
        n2=n[:,None]**2+2*Q*n[:,None]*np.cos(theta)+Q**2
        ip=(n*weight/(abs(n**2-x)+t))@((n2<=4)/(abs(n2-y)+t))@(weight*np.pi)
        ll=np.log(1+2048/t**2)
        bound=160*ll**3/np.sqrt(abs(phi(x,y,Q))+t*(Q**2+t))
        mx=max(mx,ip/bound)
        print('    Q %.4g x %.3g y %.3g t %.4g area integral %.6g ratio %.5g'%(Q,x,y,t,ip,ip/bound))
    assert mx<=1

def axial(rng):
    mx=np.zeros(5)
    for j in range(1000):
        Q=10**rng.uniform(-5.,.60)
        d=10**rng.uniform(-13.,-3.05)
        r=rng.uniform(-4.,4.)
        if j%3==0:r=0.
        if j%5==0:
            Q=min(2,Q)
            r=np.sqrt(4-Q**2)
        p=np.hypot(Q,r)
        z=rng.uniform(max(-2,-2-r),min(2,2-r))
        P=phi(1-z*z,1-(z+r)**2,Q)
        a=Q*Q*(1-p*p/4)
        b=d*(Q+d)
        s=b*2.**int(rng.uniform(0,np.log2(256/b)))
        y=np.log(2/d)
        def fn(u):return s/(s+abs(a-u*u))
        # Split into dyadic distances from an exact root to resolve narrow peaks.
        centre=np.sqrt(max(0,a))
        widths=np.geomspace(s/(np.sqrt(s+abs(a))),12,50)
        pts=sorted(set([0.,12.,centre]+[u for w in widths for u in (centre+w,centre-w) if 0<u<12]))
        I=2*sum(quad(fn,k,l,epsabs=1.e-15)[0] for k,l in zip(pts,pts[1:]))
        t=64*d*d
        ll=np.log(1+2048/t**2)
        mx=np.maximum(mx,[abs(P-(a-p*p*(z+r/2)**2)),I*np.sqrt(s+abs(a))/(32*y*s),
                b/np.sqrt(t*(Q*Q+t)), ll/(6*y),(1+np.ceil(np.log2(256/b)))/(5*y)])
    print('axial quadratic absolute error, integral ratio, b/sqrt(R), log and dyadic count ratios',mx)
    assert mx[0]<2.e-12
    assert max(mx)<=1.
    print('constant checks',160*6**3,(129**2+1)*18,3.2e5*16*32,1.7e8*(1+5*np.sqrt(2)),64*8/(2*np.pi/3)*1.4e9*35000*256)
    assert 160*6**3<=35000 and (129**2+1)*18<=3.2e5
    assert 3.2e5*16*32<=1.7e8 and 1.7e8*(1+5*np.sqrt(2))<=1.4e9
    assert 64*8/(2*np.pi/3)*1.4e9*35000*256<1.e20
if __name__=='__main__':
    rng=np.random.default_rng(2100)
    kernels(rng)
    trans(rng)
    axial(rng)
    print('PASS')
