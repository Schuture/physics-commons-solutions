"""Complex resolvents following an energy curve, Hermite extension and weak tails."""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from test_chain import norm

def family():
    rng=np.random.default_rng(44205)
    n=6; I=np.eye(n)
    X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=.14*(X+X.conj().T)
    B=np.diag([0.,.2,0.,1.,1.,.85])
    v=rng.normal(size=n)+1j*rng.normal(size=n)
    v/=np.linalg.norm(v)
    assert norm(A@B-B@A)>.1
    beta=.25
    def val(t,y,details=False):
        f=2*t+.12*np.cos(1.5*t)+.1
        p=2-.18*np.sin(1.5*t); q=-.27*np.cos(1.5*t)
        J=p*I-B
        G=np.linalg.inv(f*I-A-t*B+1j*y*J)
        g=1j*np.vdot(v,G@v)
        h=g**beta
        bg=y*q*.5*np.vdot(v,G@G@v)
        bh=beta*h*bg/g
        if details:
            assert np.linalg.eigvalsh(J).min()>.5
            assert norm(G)<=2/y
            Z=-.5j*(G.conj().T-G)
            assert norm(Z-y*(G@J@G.conj().T))<=1.e-9*(1+norm(Z))
            assert norm(Z-y*(G.conj().T@J@G))<=1.e-9*(1+norm(Z))
            assert 0<g.real<=2/y
            assert abs(bg)<=abs(q)*g.real+1.e-10
            assert abs(bh)<=beta*abs(q)*(2/y)**beta+1.e-10
            assert h.real>=np.cos(np.pi*beta/2)*abs(g)**beta-1.e-12
            V=np.linalg.inv(f*I-A-t*B+1j*y*I)
            F=1j*np.vdot(v,V@v)
            assert abs(F-g)<=np.sqrt(2*F.real*g.real)*norm(J-I)+1.e-10
            assert abs(F)<=10*abs(g)+1.e-10
        return h,bh
    for y in [.0001,.01,.12,.4,1.]:
        for t in np.linspace(-1,1,33):
            h,bh=val(t,y,True)
            if y>.05:
                s=1.e-6
                numerical=(val(t+s,y)[0]-val(t-s,y)[0]+1j*(val(t,y+s)[0]-val(t,y-s)[0]))/(4*s)
                assert abs(numerical-bh)<1.e-7
    # Cauchy-Green with subtraction at the point reflected in the bottom edge.
    l,r=-2.,2.; a,b=.2,1.5
    za=.13+.75j; zr=za.conjugate()+2j*a
    def diff(t,y):
        u=t+1j*y
        return 1/(u-za)-1/(u-zr)
    x,w=leggauss(100)
    def rule(s,t): return .5*((t-s)*x+t+s),.5*(t-s)*w
    def integral(f,u,v):
        q,p=rule(u,v)
        return sum(wj*f(xj) for xj,wj in zip(q,p))
    def line(t,y): return diff(t,y)*val(t,y)[0]
    bottom=integral(lambda t:line(t,a),l,r)/(2j*np.pi)
    p=za.imag-a
    poisson=integral(lambda t:val(t,a)[0]*p/((t-za.real)**2+p*p),l,r)/np.pi
    assert abs(poisson-bottom)<1.e-10
    rest=(integral(lambda t:-line(t,b),l,r)+
          1j*integral(lambda y:line(r,y)-line(l,y),a,b))/(2j*np.pi)
    # Duffy-type map from a square to each of four triangles meeting at za.
    vertices=[l+1j*a,r+1j*a,r+1j*b,l+1j*b]
    area=0j
    for i,p in enumerate(vertices):
        v1=vertices[(i+1)%4]-p
        J=abs(((p-za).conjugate()*v1).imag)
        def along(a0):
            def test(a1):
                v=za+a0*(p-za+a1*v1)
                return J*a0*diff(v.real,v.imag)*val(v.real,v.imag)[1]
            return integral(test,0.,1.)
        area+=integral(along,0.,1.)/np.pi
    err=abs(bottom+rest-area-val(za.real,za.imag)[0])
    assert err<1.e-7
    print("noncommuting resolvent and reflected Poisson bounds passed, integral residual %.3g"%err)

def maximal():
    # Discrete maximal and Poisson bound for nonnegative functions on the line.
    rng=np.random.default_rng(9818)
    n=401; x=np.arange(n)
    f=rng.random(n)**9
    f[117]+=30
    r=abs(x[:,None]-x[None,:])
    prefix=np.r_[0.,np.cumsum(f)]
    q=(prefix[np.minimum(n,x[:,None]+x[None,:]+1)]
       -prefix[np.maximum(0,x[:,None]-x[None,:])])/(2*x[None,:]+1)
    m=q.max(axis=1)
    for y in np.geomspace(1.,n,22):
        p=(y/(r*r+y*y))@f/np.pi
        assert np.max(p/m)<4.
    for t in np.geomspace(.01,50.,15):
        assert t*(m>t).sum()<=3*f.sum()
    print("Poisson majorization and weak estimate passed")

def hermite():
    x=np.linspace(-2,2,19)
    w=2*x+.01*np.sin(8*x)
    p=2+.08*np.cos(8*x)
    for n in range(len(x)-1):
        for m in range(n+1,len(x)):
            d=x[m]-x[n]; h=(w[m]-w[n])/d
            c=3*h-2*p[n]-p[m]; e=p[n]+p[m]-2*h
            r=np.linspace(0.,1.,100)
            val=w[n]+d*r*(p[n]+r*(c+e*r))
            der=p[n]+r*(2*c+3*e*r)
            acc=(2*c+6*e*r)/d
            assert max(abs(val[-1]-w[m]),abs(der[-1]-p[m]))<1.e-10
            assert max(abs(der-2))<.5 and max(abs(acc))<8
    print("Hermite continuation passed")

if __name__=='__main__':
    family()
    maximal()
    hermite()
