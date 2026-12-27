"""Numerical checks for the multiscale law and the uniform parameter estimates."""
import numpy as np
from scipy.special import beta,ndtr
from scipy.integrate import quad
from scipy.linalg import norm
from numpy.polynomial.legendre import leggauss
from dilute import radial_pair,volume,newton
pi=np.pi

def dipoles():
    for d in [2,3]:
        R=np.eye(d)
        Q=np.array([R-d*np.outer(e,e) for e in R])
        assert np.allclose(Q.sum(0),0.) and np.allclose((Q@Q).sum(0),d*(d-1)*R)
        for lam in [-.8,7.]:
            for c in [.4,.2,.1,.075]:
                f=volume(d,c);alpha=lam/(1+lam/d);s=d*volume(d,1.)
                b=1.3;g=radial_pair(d,c,lam,6,10);h=.0001
                def t(b):return g(2*b)@np.array([1,d-1])
                w=f*alpha**3*d*(d-1)/(s*(2*b)**d)**2
                c0=t(b)/w
                c1=(t(b+h)-t(b-h))/(2*h)/(-2*d/b*w)
                print(f'Maxwell pair d={d}, lambda={lam:4g}, r/a={c:g}, trace/leading={c0:.8f}, derivative/leading={c1:.8f}')
                assert abs(c0-1)<c and abs(c1-1)<c
def scalar(rng):
    # Within one cluster, all directed interactions of distinct balls.
    # Compare the Newton energy derivative to the leading partner term.
    for d in (2,3):
        n=2*d
        ax=np.repeat(np.eye(d),2,axis=0)
        z=(ax.T*np.tile([1.,-1.],d)).T
        b=rng.uniform(1.,2.,22)
        for a in [1.e-3,1.e-5,1.e-7]:
            def energy(x):
                t=(np.sqrt(a)*z[None,:,None,:]+a*x[:,None,None,None]*
                   ax[None,:,None,:]*np.array([1.,-1.])[None,None,:,None])
                t=t.reshape(len(b),2*n,d)
                i,j=np.triu_indices(2*n,1)
                return 2*newton(np.linalg.norm(t[:,i]-t[:,j],axis=2),d).sum(1)
            h=2.e-5
            val=(energy(b+h)-energy(b-h))/(2*h)
            pred=-4*n*a*(2*a*b)**(1-d)/(d*volume(d,1.))
            err=max(abs(val/pred-1.))
            print(f'scalar d={d}, a={a:.1g}, max relative derivative discrepancy {err:.3g}')
            assert err<3*a**((d-1)/2)+1.e-6
def anchors(rng):
    # Number of possible winners, bounded by one plus the number outside
    # the common box beating the best common priority.
    for d in (2,3):
        for R in (32,512,8192):
            j=8
            a=(2*R+1-j)**d
            b=(2*R+1+j)**d-a
            m=rng.binomial(b,-np.expm1(np.log(rng.random(200000))/a))
            print('d, R, mean competitors and predicted, P(unique)>=, second moment',d,R,m.mean(),b/(a+1),np.mean(m==0),np.mean((1.+m)**2))
            assert abs(m.mean()-b/(a+1))<.012 and np.mean(m*m)<8
def labels(rng):
    B=80
    pdf=1./beta(.5,B+1)
    var=1./(2*B+3.)
    V=quad(lambda x:pdf*(1-x*x)**B*x*x,-1.,1.)[0]
    score=lambda u:-2*B*u/(1.-u*u)
    dscore=lambda u:-2*B*(1.+u*u)/(1.-u*u)**2
    F=quad(lambda x:pdf*(1-x*x)**B*score(x)**2,-1.,1.)[0]
    assert abs(V-var)<1.e-12
    print('input variance, squared score mean',var,F)
    for L in [3,20,100,500]:
        n=30000
        Z=np.zeros(n)
        H=np.zeros(n)
        D=np.zeros(n)
        p=np.arange(L+2,2*L+5,dtype=float)**-2
        p/=np.linalg.norm(p)
        for t in p:
            x=rng.beta(B+1,B+1,size=n)*2-1
            Z+=t*x/np.sqrt(var)
            H+=t*score(x)
            D+=t*t*dscore(x)
        print(f'L={L}, weight4={np.sum(p**4):.6g}, centered normalized var={np.var(Z):.5f}, cdf at 1={np.mean(Z<1):.5f}, mean abs derivatives {np.mean(abs(H)):.5g}, {np.mean(abs(H**2+D)):.5g}')
        assert abs(np.var(Z)-1)<.03 and abs(np.mean(Z<1)-ndtr(1))<.015
        assert np.mean(abs(H))<np.sqrt(F) and np.mean(abs(H**2+D))<2.1*F
def contour(rng):
    # Small noncommuting matrix with a positive shift on the low subspace.
    # Affine-to-quadratic analytic model. Integrate P(z)^{-1} and its derivative
    # using direct quadrature and the Cauchy-Green shift through a narrow peak.
    n=6; c=3
    X=np.diag([1.]*c+[0.]*(n-c))
    Z=rng.normal(size=(n,n))
    H=X@(Z.T@Z/n+np.eye(n))@X
    D=rng.normal(size=(n,n)); D=.02*X@(D+D.T)@X
    Z=rng.normal(size=(n,n))
    A=.015*(Z+Z.T)+np.diag([0.,.02,-.01,-2.,3.,4.])
    I=np.eye(n)
    derivs=[np.polynomial.Polynomial([1,0,-1])**80/beta(.5,81)]
    for j in range(10):derivs.append(derivs[-1].deriv())
    # Use factorized derivatives to avoid numerical cancellation near endpoints.
    u=np.polynomial.Polynomial([1.,0.,-1.])
    Q=[np.polynomial.Polynomial([1./beta(.5,81)])]
    for j in range(10):Q.append(u*Q[-1].deriv()+(80-j)*u.deriv()*Q[-1])
    def der(x,j):return Q[j](x)*u(x)**(80-j)
    M=8
    def weights(x,y):
        w=der(x,0);t=1.
        for j in range(1,M+1):
            t*=1j*y/j
            w=w+der(x,j)*t
        return w,.5*der(x,M+1)*t
    def inv(x,y,eta):
        t=(x+1j*y)[...,None,None]
        return np.linalg.inv(A-1j*eta*I-t*H-t*t*D)
    # Uniform directional estimate at tiny offsets
    for eta in [1.e-2,1.e-6,1.e-10]:
        x=rng.uniform(-1.,1.,400)
        y=np.exp(rng.uniform(-23.,-.2,len(x)))
        S=inv(x,y,eta)
        bound=np.max(np.linalg.norm(S,axis=(1,2))*(eta+y))
        assert bound<4.
        print('eta, max (eta+y) times inverse norm',eta,bound)
    eta=.018
    def r(x,y):
        g=inv(x,y,eta)
        return np.stack([g[...,0,0],(g@g)[...,0,0]],axis=-1)
    x,s=leggauss(480)
    y,w=leggauss(56)
    top=.043
    y=(y+1)*top/2;w=w*top/2
    U,V=np.meshgrid(x,y)
    shift=np.sum(s[:,None]*weights(x,top)[0][:,None]*r(x,top),axis=0)
    shift+=2j*np.einsum('ij,ijk->k',np.outer(w,s)*weights(U,V)[1],r(U,V))
    from scipy.integrate import quad_vec
    direct=quad_vec(lambda x:der(x,0)*r(np.array(x),0.),-1.,1.,epsabs=1.e-12,epsrel=1.e-11)[0]
    print('positive contour comparison',shift,direct,'absolute error',np.abs(shift-direct))
    assert np.max(np.abs(shift-direct))<2.e-9
if __name__=='__main__':
    rng=np.random.default_rng(82941)
    dipoles()
    scalar(rng)
    anchors(rng)
    labels(rng)
    contour(rng)
    print('all hierarchy checks passed')
