"""Numerical checks of weighted sphere tests, interpolation and a parameter scan.
Here the singular model power p=1.5 is a trial profile only.
"""
from math import exp, sinh, sqrt, cosh
from itertools import product
def C(t,s):
    u,v=sorted((t,s))
    return 2/(v*(sqrt(v+u)+sqrt(v-u)))
def sim(t,s):
    return max(s,t)**-1.5*(1+min(t/s,s/t)**2*(sqrt(2)-1))
def quad(f,n=10000):
    return sum(f((i+.5)/n) for i in range(n))/n
def integral(p,z,w,n=10000):
    return quad(lambda t: t*t*C(p,t)*(w*C(z,t))**3+
              C(p,1/t)*(w*C(z,1/t))**3/t**4,n)
def check():
    for v in [0.001,.01,.1,.4,1.,5.,10.,20.]:
        assert exp(-4*v)*(sinh(v)/v-1)<.014/sqrt(5)
        assert sinh(v)/v-1<=v*v/6+v**4*cosh(v)/120+1.e-15
        for t in (1.,1.02,1.1,1.3,1.8,2.,2.1,5.,30.):
            assert exp(-v*(t-1))*sinh(v)/v<=1+max(0,2-t)**3*(sinh(v)/v-1)+1.e-14
    print('Laplace-mode bounds checked')
    a,b,h=.16,5,.07
    for j in range(5000):
        t=(j+.5)/200
        assert C(t,a)<=sim(t,a)+1e-12
        out=1+(t/b)**2 if t<=b else b/t*(1+max(0,2-t/b)**3)
        assert C(t,b)*b**1.5<=out+1e-12
    for p,v in [(1+h,a),(1-h,b)]:
        Z=integral(p,v,1 if v<1 else v**1.5)
        P=integral(p,p,1.)
        print('p=1.5 predictor at %.2f I_Z=%.6f I_P=%.6f'%(p,Z,P))
        assert Z<(45 if v<1 else 114) and P<20
def scan():
    # Direct quadrature to compare trial shifts, not used for the theorem.
    a,b=.16,5.
    c=sqrt(2)
    for h in [.02,.04,.06,.07,.08,.10,.12,.15]:
        p,m=1+h,1-h
        f=.8/c
        w=b**1.5
        gap=w*C(a,b)-(C(a,1)+w*C(b,1))**2/(2*c)+f*(C(a,p)+w*C(b,m))-f*f*(C(p,p)+C(m,m))/2
        cost=0
        for x,y,W,fac in [(p,a,1,6/(1.6*h)**1.5),(m,b,w,12/(1.15*h)**1.5)]:
            U=integral(x,y,W,3000)
            V=integral(x,x,1,3000)
            cost+=f*(fac*6)**.25*sqrt(sqrt(W*C(x,y)*U)+f*f/3*sqrt(C(x,x)*V))
        print('trial shift %.3f gap %.6f ratio^4 %.6g'%(h,gap,(cost/gap)**4))
if __name__=='__main__':
    check()
    scan()
