"""Small numerical checks of the random-phase obstruction TYPICAL.md."""
from math import pi,log,sqrt,exp
import numpy as np
from flat_search import Orbit
from period_tuning import Spectrum,grid
from itertools import product
from scipy.special import ndtr
rng=np.random.default_rng(12713913)

def rectangle(h,n):
    a=np.array([-h-1j*h,1+2*h-1j*h,1+2*h+1j*h,-h+1j*h])
    b=np.roll(a,-1)
    u,w=np.polynomial.legendre.leggauss(n)
    z=(a+b+(b-a)*u[:,None])*.5
    wt=(b-a)*w[:,None]*.5/(2j*pi)
    return z.ravel(),wt.ravel()

def flow(n):
    s=Spectrum(*grid(n,.82),72)
    O=Orbit(s,40)
    a=rng.uniform(0,2*pi,(1,n))
    h=.6
    z,wt=rectangle(h,42)
    def value(t):
        p=O.inverse(a+t*s.omega,tol=5.e-14)[0]
        u=s.m+.5*s.g*np.cos(p)
        speed=-.5*s.g*np.sin(p)*s.phi_speed(p)
        Z=z[:,None]-s.m
        f0=np.prod((z[:,None]-u)/Z/np.sqrt(1-(s.g/(2*Z))**2),axis=1)
        f1=-f0*np.sum(speed/(z[:,None]-u),axis=1)
        q=2*np.sum(s.m-u)
        assert abs(2*wt@f0-q)<1.e-11
        lin=((s.m-u)/Z).sum(1)
        if np.max(abs(s.g[:,None]/Z.T))<.9:
            assert np.max(abs(np.log(f0)-lin))<=2/(n*h*h)
        # Monotone denominator variation estimate in Abel summation.
        coef=1/Z
        assert max(np.sum(abs(np.diff(coef,axis=1)),axis=1))<4/h
        assert np.max(abs(lin))<=5/h*np.max(abs((s.m-u).cumsum()))
        for i in range(n):
            den=abs(u[i]-s.m)
            den[i]=1.
            term=np.sqrt(abs((u[i]-s.a)*(u[i]-s.b)))/(abs(u[i]-u)+(np.arange(n)==i))
            term[i]=1.
            assert np.prod(term)<=25*n
            assert abs(speed[i])<=1.1*s.g[i]*np.prod(term)+1.e-12
        return q,u,f0,f1
    q,mu,f,f1=value(0.)
    d=1.e-5
    df=(value(d)[2]-value(-d)[2])/(2*d)
    dd=(value(d)[3]-value(-d)[3])/(2*d)
    assert max(abs(df-f1))<1.e-7
    R=2*q*(f-1)+2*z*(f-1)**2/f+f1**2/(2*f)
    err=np.max(abs(dd+4*z*(f-1)-2*q-R))
    assert err<1.e-7
    t=.7
    u,w=np.polynomial.legendre.leggauss(18)
    integral=0.
    for v,weight in zip(u,w):
        b=t*(v+1)*.5
        for sign in [1.,-1.]:
            x,_,y,y1=value(sign*b)
            F=2*x*(y-1)+2*z*(y-1)**2/y+y1**2/(2*y)
            kernel=np.sin(2*np.sqrt(z)*(t-b))/(2*np.sqrt(z))
            assert np.amax(abs(kernel))<20*t
            assert abs(wt@kernel)<1.e-10
            integral+=.25*t*weight*kernel*F
    even=(value(t)[0]+value(-t)[0])*.5
    cs=np.cos(2*np.sqrt(z)*t)
    main=2*np.cos(2*np.sqrt(s.m)*t)@(s.m-mu)
    approx=2*wt@(cs*(f-1)+integral)
    assert abs(approx-even)<1.e-9
    assert abs(2*wt@(cs*(((s.m-mu)/(z[:,None]-s.m)).sum(1)))-main)<1.e-9
    print('n',n,'second derivative, even Duhamel error, linearization error x n',
          err,abs(approx-even),n*abs(main-even))

def block():
    # Test the coefficient estimates on many nonidentical interval systems.
    g=np.arange(1,50000)
    ratio=np.sqrt(1.01)*np.exp(-sum(np.log(1-.96**2/g**2)))
    p=2*sum(1-np.sqrt(1-.96**2/(16*g)**2))
    assert ratio<40 and p<.012
    assert .012*(exp(1)-1)-.05<-.025
    print('oscillation product, active edge sum',ratio,p)
    n=2**18
    idx=np.arange(n//4,n,16)
    x=(idx+rng.uniform(-.5,.8,len(idx)))/n
    m=5
    times=np.arange(1,2*m+1)*15.
    A=np.cos(2*times[:,None]*np.sqrt(x))
    A=A[1::2]-A[::2]
    B=16*A@A.T/n
    assert np.linalg.eigvalsh(B).min()>.6
    lower=1.
    for _ in range(50):
        I=np.arange(len(idx)).reshape(-1,128)
        selected=np.take_along_axis(I,rng.random(I.shape).argsort(axis=1)[:,:116],1).ravel()
        D=A[:,selected]
        val=min(np.linalg.eigvalsh(16*D@D.T/n))
        assert val>.54
        lower=min(lower,val)
    # At each frequency the exact cosine integral can be evaluated by parts.
    for t in times:
        y,w=np.polynomial.legendre.leggauss(210)
        avg=.375*w@np.cos(2*t*np.sqrt(.625+.375*y))
        assert abs(avg)<2/t
    print('full scaled Gram eigenvalues',np.linalg.eigvalsh(B),'min after deletions',lower)
    for n in [32,128,4096]:
        z=rng.uniform(-.48,.48,n)
        x=np.arange(1,n+1)+rng.uniform(-.005,.005,n)
        i=n//2
        for d in (2,5,10,14):
            J=abs(np.arange(n)-i)>=d
            y=x[i]+.25-x[J]
            r=(y-z[J])/y/np.sqrt(1-(.455/y)**2)
            assert max(abs(np.log(r)+z[J]/y)*(i-np.arange(n)[J])**2)<5.
            assert np.prod(r)<25*n
    print('far product expansions passed')

def gaussian():
    # Small tilted sums with a smoothing Gaussian. Check comparison to
    # the local Gaussian by computing the smoothed density directly.
    n=14
    m=2
    A=rng.uniform(-.3,.3,(m,n))
    mu=rng.uniform(.2,.8,n)
    sig=.55
    G=(A*(mu*(1-mu)))@A.T+sig**2*np.eye(m)
    choice=np.array(list(product([0.,1.],repeat=n)))
    prob=np.where(choice,mu,1.-mu).prod(1)
    X=(choice-mu)@A.T
    assert abs(prob.sum()-1.)<1.e-10
    err=0.
    for _ in range(80):
        y=rng.uniform(-1.,1.,m)
        s=np.linalg.solve(G,y)
        density=prob@np.exp(-np.sum((X-y)**2,1)/(2*sig*sig))/(2*pi*sig**2)
        norm=np.exp(-s@y/2)/(2*pi*np.sqrt(np.linalg.det(G)))
        assert density<2*norm
        err=max(err,abs(density/norm-1))
        v=rng.normal(size=m)
        u=s+1j*v
        exact=(prob@np.exp(X@u))*np.exp(.5*sig**2*(u@u))
        exact2=np.prod((1.-mu)*np.exp(-mu*(u@A))+mu*np.exp((1-mu)*(u@A)))*np.exp(.5*sig**2*(u@u))
        assert abs(exact-exact2)<1.e-9
        u=u*.025
        for i in range(n):
            r=(u@A)[i]
            h=(1.-mu[i])*np.exp(-mu[i]*r)+mu[i]*np.exp((1-mu[i])*r)
            assert abs(np.log(h)-.5*mu[i]*(1.-mu[i])*r**2)<2*abs(r)**3+1.e-14
    print('small smoothed density ratios within',err,'of one')
    for R in [.01,.2,1.,4.]:
        x=np.linspace(-8,8,101)
        assert max(ndtr(x+R)-ndtr(x-R))<=2*ndtr(R)-1+1.e-12
    for m in [3,6,18]:
        a=rng.normal(size=(m,m))
        G=.01*np.eye(m)+a@a.T
        # Gaussian comparison by adding a shared random displacement.
        assert np.linalg.eigvalsh(G)[0]>=.01-1.e-10
        v=rng.normal(size=(2000,m))@a
        b=.05
        pred=np.mean((ndtr((b-v)*10)-ndtr((-b-v)*10)).prod(1))
        assert pred<=(2*ndtr(b*10)-1)**m
    print('independent Gaussian box checks passed')

def scales():
    for L in (1.e5,1.e6,1.e9):
        assert .036+.45+1-1.5+log(2048)/L<-.013
        assert (.05*sqrt(L)+1)**2/2+log(3)<.002*L
        assert log(1000*L)/L<.001
        assert .04+.024-.5+log(1.e5)/L<-.43
        assert 2*.04-.72+log(1.e5)/L<-.63
        assert -.5+.04+.08+.011+log(100)/L<-.36
        assert 4*log(10)+.05*L<.051*L
        assert .05-.024/2>.037
        assert .08-.01>.06
        assert .036<.04
        assert .012+.024+log(2.)/L<.04
    # energy bracketing with varying center and contrast
    for _ in range(2000):
        n=5000
        d=rng.uniform(.00001,.25)
        lam=rng.uniform(.8,1.2)
        for h in [+1,-1]:
            E=lam+h*(4.+rng.uniform(-1.,1.))/n
            assert 0<abs(E-lam)*(1-d/(1-d))
            assert abs(E-lam)/(1-d)<7/n
        assert 14/(lam-7/n)<20
    print('log and pencil margins passed')

if __name__=='__main__':
    for n in [4,9,18,35]:flow(n)
    block()
    gaussian()
    scales()
