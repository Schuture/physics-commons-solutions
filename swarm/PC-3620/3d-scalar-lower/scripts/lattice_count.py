"""Matrix contour and scalar checks for LATTICE.md. Numerical tests only."""
from math import pi, log, exp, sqrt, sin, cos
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

rng=np.random.default_rng(52372)


def elementary():
    radii=np.linspace(.9999,1.0001,200)
    least=1.e50
    for length in np.geomspace(10,100000,281):
        ks=np.where(abs(np.cos(length*radii))>=.5,length,2*length)
        t=ks*radii
        g=np.abs(4*pi*(np.sin(t)/ks-radii*np.cos(t)))
        least=min(min(g),least)
    assert least>=4.
    print('minimum scaled free coefficient in length tests',least)
    for L in [1.,3.,10.,20.,80.]:
        z=4*pi*(sin(L)-L*cos(L))/L**3
        v=pi*quad(lambda x:(1.-x*x)*cos(L*x),-1,1,epsabs=1.e-13)[0]
        assert abs(z-v)<1.e-12
    # Algebraic inertia comparison with outside modes of both signs.
    for n in range(2,40):
        for _ in range(10):
            t=.02
            D=rng.uniform(-.42,.42,n)
            D[:n//3]*=.22
            R=rng.standard_normal((n,n))
            W=.1*(R+R.T)/sqrt(n)
            J=1./np.sqrt(t+abs(D))
            K=J[:,None]*W*J
            A=np.linalg.eigvalsh(K)
            count=sum(abs(A)>.5)+sum(abs(D)<=3*t)
            R=rng.standard_normal((n,n))
            B=.06*R/np.linalg.norm(R,2)
            Y=np.diag(rng.uniform(.4,5.,n)*rng.choice([-1,1],n))
            arr=np.block([[np.diag(D)+W,B],[B.T,Y]])
            diff=sum(np.linalg.eigvalsh(arr)<0)-sum(D<0)-sum(np.diag(Y)<0)
            assert abs(diff)<=count
    print('380 comparisons with the outside Schur block passed')
    assert .75/sqrt(3)-.01-.01>.4
    assert .01**3*(.75**6)**3>1.e-9
    for x in [50*log(10.)-log(27.),145.,200.,300.,1200.]:
        for l in [.5*(x+log(27.))-log(2.),5*x/6+log(2)]:
            assert l<1+x
            assert 8*exp(l-x)<.01
            assert -5*x+4*l<=-5*x/3+log(16)+1.e-10
            assert np.logaddexp(0.,-2*x/3+l)-2*x<=-5*x/3
            assert -x-6*l<=-5*x/3
    print('endpoint exponents and scale conditions passed')


def g(x):
    return (1-(100*x)**2)**6


def contour(n,freq):
    # One large-cube line and an exactly integrated step count.
    y=1./freq
    p=1+rng.uniform(-.007,.007,n)
    d=0.0001
    q=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    q=q+q.conj().T
    np.fill_diagonal(q,0.)
    B=d*q/np.linalg.norm(q,2)
    D=lambda x:(p+x)**2-1.
    def root(j):
        f=lambda x:np.linalg.eigvalsh(np.diag(D(x))+B)[j]
        return brentq(f,-.01,.01,xtol=2.e-15)
    z0=np.sort(1.-p)[::-1]
    z=np.array([root(j) for j in range(n)])
    bump=lambda x:np.cos(freq*x+.3)*g(x)
    exact=sum(quad(lambda t:bump(t),a,b,epsabs=2.e-16)[0] for a,b in zip(z0,z))
    def h(x):
        A=np.diag(D(x))+B
        return np.sum(np.log(np.linalg.eigvals(A)))-np.sum(np.log(D(x)))
    # Use a quadrature of the trace of the interpolated resolvent too.
    def ih(x):
        v,w=np.polynomial.legendre.leggauss(20)
        return .5*sum(wj*np.trace(np.linalg.solve(np.diag(D(x))+.5*(tj+1)*B,B)) for tj,wj in zip(v,w))
    eta=0.
    for x in [-.012,-.006,.002,.009]:
        a=x+1j*y
        I=h(a)
        assert abs(I-ih(a))<1.e-10
        R=1./D(a)
        assert max(abs(R))<=2/y
        L=R[:,None]*B
        T=sum(((-1)**(m+1))*np.trace(np.linalg.matrix_power(L,m))/m for m in range(2,5))
        eta=max(abs(I-T),eta)
        assert abs(I-T)<n*2*(d*max(abs(R)))**5+1.e-12
    def integral(a,b):
        return quad(lambda t:np.imag((b-a)*h(a+(b-a)*t)*bump(a+(b-a)*t)),0,1,epsabs=1.e-16,limit=200)[0]/pi
    top=integral(-.01+1j*y,.01+1j*y)
    left=integral(-.01,-.01+1j*y)
    right=integral(.01,.01+1j*y)
    err=abs(exact-top-left+right)
    print('n=%2d L=%g count=%.7g, displaced=%.7g, end contributions %.6g, error %.4g log tail %.4g'%(n,freq,exact,top,left-right,err,eta))
    assert err<1.e-12
    assert abs(left)+abs(right)<1.e3*300**6*n*d*y**6


def slow_fast():
    n=23
    p=rng.uniform(-.0045,.0045,(n,3))
    p[:,0]+=1.
    d=p[:,None,:]-p
    s=np.linalg.norm(d,axis=2)
    q=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    E=q+q.conj().T
    np.fill_diagonal(E,0.)
    E*=.00001/np.linalg.norm(E,2)
    f=lambda t:np.maximum(0,np.minimum(1,2-abs(t)))
    def cut(a):return E*f(d/a).prod(axis=2)
    a=.003
    y=.0012
    R=1./(np.sum(p*p,axis=1)-1.-y*y+2j*y*p[:,0])
    B=cut(a)
    C=cut(a/20)
    W=E-B
    assert np.all(abs(W[s<=a])<1.e-14)
    q=np.diag(np.sqrt(abs(R)))
    r=np.diag(R)
    for m in range(2,5):
        full=np.trace(np.linalg.matrix_power(r@E,m))-np.trace(np.linalg.matrix_power(r@B,m))
        T=0.
        for j in range(m):
            M=[B]*j+[W]+[E]*(m-j-1)
            cur=np.eye(n)
            for A in M:cur=cur@r@A
            T+=np.trace(cur)
            low=np.eye(n)
            for k in range(m):low=low@r@(W if k==j else C)
            assert abs(np.trace(low))<1.e-20
            norm=np.prod([np.linalg.norm(q@A@q,'fro' if k in [j,(j+1)%m] else 2) for k,A in enumerate(M)])
            assert abs(np.trace(cur))<norm
        print('degree %d two fast transfer decomposition error %.4g'%(m,abs(full-T)))
        assert abs(full-T)<1.e-17
    # Restrict the paths to within 4*m*a of their first index
    b=.001
    A=cut(b)
    for m in (2,3,4):
        for j in range(n):
            ids=np.where(s[j]<4*m*b)[0]
            t=np.where(ids==j)[0][0]
            mat=r@A
            diff=np.linalg.matrix_power(mat,m)[j,j]-np.linalg.matrix_power(mat[np.ix_(ids,ids)],m)[t,t]
            assert abs(diff)<1.e-16
    print('slow cycle restriction passed')


def angular():
    # Model amplitude factors with angular derivatives on the required scales.
    for L in [80.,230.,750.,3200.]:
        x,w=np.polynomial.legendre.leggauss(100)
        w=w*.5
        M=int(np.ceil(L/25))
        t=np.linspace(0.,pi,M+1)
        u=t[:-1,None]+(x[None,:]*.5+.5)*pi/M
        for a in [.002,.03,.15]:
            y=1/L
            h=max(y,a*a)
            lam=1+a/y
            z=3*a*np.sin(u)+1.1*a*np.cos(u)
            zp=3*a*np.cos(u)-1.1*a*np.sin(u)
            v=1j*y+z
            f=(1j*y/v)**2
            df=-2*f*zp/v
            ddf=f*(6*(zp/v)**2+2*z/v)
            assert max(abs(df).flat)<20*lam
            assert max(abs(ddf).flat)<100*lam**2
            co=np.cos(u);si=np.sin(u)
            interior=abs(co)<1.-h
            d2=ddf/si**2-df*co/si**3
            major=100*(lam**2/si**2+lam/si**3)
            assert max((abs(d2)/major)[interior])<=1
            J=abs(np.sum(w*si*f*np.exp(1j*L*co))*pi/M)
            assert J<1.e3*100*h*(1+log(L))
            print('L=%4d a=%5.3f angular integral=%.6g h=%.5g ratio %.4g'%(L,a,J,h,J/h))
    x=np.linspace(-.01,.01,101)
    for y in [1.e-4,1.e-6]:
        gp=-12.e4*x*(1-(100*x)**2)**5
        assert np.max(abs(g(x+1j*y)-g(x)-1j*y*gp))<1.e8*y*y


if __name__=='__main__':
    elementary()
    for n in [2,6,12]:
        for length in (400,1800):contour(n,length)
    slow_fast()
    angular()
