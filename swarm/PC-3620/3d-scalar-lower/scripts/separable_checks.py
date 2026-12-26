"""Numerical tests for the obstruction in the separable class.
The one-dimensional examples have nonnegative piecewise constant q.
For integrals use a finite cutoff. These tests are not proof.
"""
import numpy as np
from scipy.optimize import brentq
from math import pi, sqrt


def halftrace(k, pieces):
    # Propagate the fundamental matrix at spectral parameter k^2.
    a,d=1.,1.
    b,c=0.,0.
    for ell,q in pieces:
        kk=np.sqrt(k**2-q+0.j)
        C=np.cos(ell*kk)
        S=ell*np.sinc(ell*kk/pi)
        a,b,c,d=C*a+S*c,C*b+S*d,-kk**2*S*a+C*c,-kk**2*S*b+C*d
    return (a+d)*.5


def gamma(k,pieces):
    L=sum(ell for ell,q in pieces)
    return abs(np.arccosh(halftrace(k,pieces)).real)/L


def riccati(R,pieces):
    # f = y'/y - R, y''=(R^2+q)y. Map f across each layer exactly.
    def fnext(f,ell,q):
        k=sqrt(R**2+q)
        v=np.tanh(k*ell)
        return ((R+f)+k*v)/(1+(R+f)/k*v)-R
    L=sum(ell for ell,q in pieces)
    w=max(q for ell,q in pieces)
    f=0.
    for i in range(10):
        for ell,q in pieces:
            f=fnext(f,ell,q)
    f0=f
    m1=m2=0.
    for ell,q in pieces:
        h=np.linspace(0.,ell,3001)
        vals=fnext(f,h,q)
        assert vals.min()>=-1.e-12 and vals.max()<=w/(2*R)+1.e-12
        m1+=np.trapezoid(vals,h)/L
        m2+=np.trapezoid(vals*vals,h)/L
        f=vals[-1]
    assert abs(f-f0)<1.e-10
    return m1,m2


def test_layer(pieces):
    L=sum(ell for ell,q in pieces)
    w=max(q for ell,q in pieces)
    mean=sum(ell*q for ell,q in pieces)/L
    print('layers',pieces, 'period', L)
    k=np.linspace(0,25,400001)
    g=gamma(k,pieces)
    assert np.all(k*g<=w/2+1.e-12)
    I0=2*np.trapezoid(g,k)/pi
    I2=2*np.trapezoid(k*k*g,k)/pi
    print(f'  first integral/pi={I0:.8g} limit={mean/2:.8g}, second integral/pi={I2:.8g} bound={w*w/8:.8g}')
    # finite grid errors around narrow gaps are allowed
    assert abs(I0-mean/2)<1.e-4 and I2<=w*w/8+0.0001
    for R in [1.,2.,5.,10.]:
        m1,m2=riccati(R,pieces)
        v=gamma(1j*R,pieces)
        assert abs(v-(R+m1))<2.e-6
        assert abs(m2+2*R*m1-mean)<2.e-5
        assert R**2*m2/2<=w*w/8+1.e-8
        poisson=2*np.trapezoid(R**2/(R**2+k*k)*g,k)/pi
        print(f'  R={R:4.0f} Riccati closure err={v-(R+m1):+.4g}, Poisson err={R*(v-R)-poisson:+.4g}, moment via Riccati={R**2*m2/2:.6g}')
        assert abs(R*(v-R)-poisson)<1.e-4
    for x,y in [(0.4,0.7),(1.,0.2),(1.8,1.5)]:
        poisson=y+y*np.trapezoid(g*(1/((k-x)**2+y**2)+1/((k+x)**2+y**2)),k)/pi
        assert abs(poisson-gamma(x+1j*y,pieces))<1.e-4
    # Intervals where |halftrace|>1 are the gaps. Refine endpoints.
    cross=np.flatnonzero((g[1:]>0.)!=(g[:-1]>0.))
    roots=[brentq(lambda t:abs(halftrace(t,pieces))-1,k[j],k[j+1])**2 for j in cross]
    worst=0.
    dist_integral=0.
    count=0
    for a,b in zip(roots[1::2],roots[2::2]):
        a0=max(a,w)
        if a0>=b:continue
        count+=1
        t=a0+(b-a0)*np.linspace(0.0001,0.9999,101)
        d=np.minimum(t-a,b-t)
        v=gamma(np.sqrt(t),pieces)
        assert np.all(d<=v*np.sqrt(4*t+5*v*v)+2.e-7)
        assert np.all(d<=np.sqrt(21*t)*v/2+2.e-7)
        worst=max(worst,np.max(d/(1.e-10+np.sqrt(21*t)*v/2)))
        dist_integral+=(b-a)**2/4-((a0-a)**2/2 if a0<=(a+b)/2 else (b-a)**2/4-(b-a0)**2/2)
    upper=pi*sqrt(21)*w*w/16
    print(f'  {count} interior gaps, max dist/bound={worst:.6g}, area={dist_integral:.6g} <= {upper:.6g}')
    assert dist_integral<upper


def triple_test():
    # Test distance reduction in a finite diagonal model with exactly known spectrum.
    rng=np.random.default_rng(2203)
    m=0.
    for _ in range(1000):
        delta=rng.uniform(.001,.5)
        w=2*delta*np.sort(rng.dirichlet([1.,1.,1.]))
        assert w[0]**2+w[1]**2<=delta**2
        E=1+delta
        d3=w[2]*rng.random()
        v=E-d3
        A=rng.random(10)*2
        B=rng.random(10)*2
        g=abs(A[:,None]+B-v).min()
        t=np.linspace(w[0],v-w[1],51)
        assert t[-1]-t[0]>=1-delta-1.e-12
        d=abs(t[:,None]-A).min(axis=-1)+abs(v-t[:,None]-B).min(axis=-1)
        assert min(d)>=g-1.e-12
        m=max(m,(w[0]**2+w[1]**2)/delta**2)
    print('1000 finite sum models passed, max normalized square sum',m)


if __name__=='__main__':
    for layer in [[(1.,0.),(2.7,.5)], [(1.,.11),(4.,0.),(2.,.2)],
                  [(2.,.02),(2.3,.08),(1.,.004),(1.75,.04)]]:
        test_layer(layer)
    triple_test()
