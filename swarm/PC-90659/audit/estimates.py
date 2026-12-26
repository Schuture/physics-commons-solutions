"""Numerical stress tests of auxiliary upper bound estimates.
No numerical bound in this script replaces a proof. Seed and sizes fixed.
"""
from math import sqrt, pi, log
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from graph import Model,close

rng=np.random.default_rng(3940659)

def concentration():
    # Small compact tilted measure in R². Test Poincare and convex domination
    # after whitening a n=m=1 Gaussian determinant weight.
    x,w=leggauss(96)
    U,V=np.meshgrid(x,x)
    a=(U*V).ravel()
    for t,r in [(.13,.38),(.38,.33),(.8,.24),(.95,.13)]:
        X,Y=r*U,r*V
        weight=np.outer(w,w)*np.exp(-(X**2+Y**2)/(2*t))*(1+X*Y/2)**2
        weight=weight/weight.sum()
        cov=np.array([[t,t*t],[t*t,t]])/(1-t*t)
        z,L=np.linalg.eigh(2*cov)
        h=L@np.diag(1/np.sqrt(z))@L.T
        S=h@np.stack([X.ravel(),Y.ravel()])
        for j in range(10):
            c=rng.normal(size=2)
            c/=np.linalg.norm(c)
            F=(c@S).reshape(X.shape)
            f=np.exp(F/3)+F**3
            df=np.exp(F/3)/3+3*F**2
            lhs=weight.ravel()@(f.ravel()-weight.ravel()@f.ravel())**2
            rhs=np.sum(weight*df**2)
            assert lhs<=rhs+1e-10
            for b in range(1,6):
                assert np.sum(weight*F**(2*b))<=np.prod(np.arange(1,2*b,2))+1e-10
    print("Poincare and convex comparison: compact determinant tests passed")

def matrix_tests():
    # Correlated rectangular Gaussian and determinant derivatives
    m,n=7,4
    X=rng.normal(size=(10,m,n))*.3
    R=np.sum(X.transpose(0,2,1)@X,0)
    L=np.sum(X@X.transpose(0,2,1),0)
    samples=np.einsum('ki,imn->kmn',rng.normal(size=(4000,len(X))),X)
    A=samples.transpose(0,2,1)@samples
    for b in [2,3,4,6]:
        mc=2*np.mean(np.trace(np.linalg.matrix_power(A,b),axis1=1,axis2=2))
        exact=(2*b-1)**b*(np.trace(np.linalg.matrix_power(R,b))+np.trace(np.linalg.matrix_power(L,b)))
        assert mc<exact
    for j in range(200):
        X,Y,V,W=[rng.normal(size=(m,n)) for _ in range(4)]
        r=rng.uniform(.005,.33)
        X*=r/np.linalg.norm(X,ord=2)
        Y*=r/np.linalg.norm(Y,ord=2)
        A=np.eye(n)+Y.T@X/2
        K=np.linalg.inv(A)@Y.T
        dK=np.linalg.inv(A)@W.T@np.linalg.inv(np.eye(m)+X@Y.T/2)-K@V@K/2
        dH=2*np.trace(np.linalg.inv(A)@(W.T@V/2))
        dA=(Y.T@V+W.T@X)/2
        dH=2*(dH-np.trace(np.linalg.matrix_power(np.linalg.solve(A,dA),2)))-2*np.sum(W*V)
        assert abs(dH)<10*r*r*(np.sum(V**2)+np.sum(W**2))
        assert np.linalg.norm(K-Y.T)<=np.linalg.norm(X,ord=2)*np.linalg.norm(Y,ord=2)*np.linalg.norm(Y)
        G=lambda X,Y:np.linalg.solve(np.eye(n)+Y.T@X/2,Y.T)
        eps=1e-5
        close((G(X+eps*V,Y+eps*W)-G(X-eps*V,Y-eps*W))/(2*eps),dK,1e-8)
    M=Model(dim=3,HF=1,cut=2)
    n=M.n
    qform=np.zeros_like(M.A)
    for q,U in M.modes:
        C=U[n:,:n]
        B=M.bC(C)
        a=np.max(abs(M.data[q][3])) if q in M.data else 0.
        assert np.linalg.norm(B,2)<=sqrt(2)*a+1e-13
        qform+=M.v(q)*np.outer(C.ravel(),C.ravel())
    eig=max(np.linalg.eigvalsh(qform))
    rhs=max(M.v(k)*len(lune) for k,lune in M.trans.items())
    close(eig,rhs)
    # Quadratic mover Wick bound uses PSD order twice.
    for k,U in M.modes:
        P,H=U[n:,n:],U[:n,:n]
        shift=np.kron(P,np.eye(n))-np.kron(np.eye(M.m),H.T)
        mom=np.trace(M.A@shift@M.A@shift.T)
        part=np.trace(M.N@shift@M.N@shift.T)
        assert part>=-1e-12 and part<=mom+1e-11
    print("Schatten moments, tilt Hessian, covariance, mover and transfer bounds passed")

def flat_test():
    # Integrate on a radial ray. The centers of the four spheres are fixed
    # by the two transfers. The unweighted signed overlap vanishes to 2nd order.
    worst=0.
    def endpoint(n,a):
        return 1+np.dot(n,a)-sqrt(1-np.dot(a,a)+np.dot(n,a)**2)
    for i in range(8000):
        n=rng.normal(size=3)
        n/=np.linalg.norm(n)
        k,l=rng.normal(size=(2,3))
        r=10**rng.uniform(-5,-1.3)
        k,l=k*r/np.linalg.norm(k),l*r*rng.uniform(.2,1)/np.linalg.norm(l)
        q=l-k
        A,B,C=map(lambda v: endpoint(n,v),[k,l,q])
        a,b,c=map(lambda v: np.dot(n,v),[k,l,q])
        flat=max(0,min(a,b))-max(0,b-max(0,c))
        assert abs(flat)<2e-15
        assert max(abs(A-a),abs(B-b),abs(C-c))<=5*r*r
        diff=max(0,min(A,B))-max(0,B-max(0,C))
        worst=max(worst,abs(diff)/r**2)
        assert abs(diff)<12*r*r
    print("flat-ray samples 8000, max absolute overlap difference / r^2",worst)

def discretization():
    # Longitudinal height mode counting in Fermi units, including floor.
    for h,q,lam in [(.025,.2,.015),(.025,.5,.02),(.04,1.2,.10)]:
        grid=np.arange(-round(1/h),round(1/h)+1)*h
        xx,yy=np.meshgrid(grid,grid)
        area=(xx**2+yy**2).ravel()
        total,inv=0,0
        for s in grid:
            count=np.sum((area+s*s<=1+1e-14)&(area+(s+q)**2>1+1e-14))
            if count:
                assert q*s+q*q/2>0
                total+=count
                inv+=count/(q*s+q*q/2+lam)
        assert h**3*total<=8*q
        assert h**3*inv<=4*pi
    for e in [1e-8,.001,.01,.1]:
        for gap in [1e-6,.001,.04,.8,3]:
            d=lambda t: abs(1/(1j*t-gap-e)-1/(1j*t-gap))
            f=lambda gap,x: gap/(gap**2+x**2)
            change=quad(lambda t: abs(f(1,t)-f(1+e/gap,t)),0,np.inf,points=None,limit=200)[0]
            assert change<pi*e/gap+2e-8
            for t in (0.,.0001,.5,4.,1.e4):
                assert d(t)<2*sqrt(e)*(gap**2+t**2)**(-.75)
    print("lune counting and floor variation tests passed")
def warp_test():
    # Sine ramp of length beta, normalized in the unit interval. Check
    # antiderivative, orbital norms, pushed Fourier phases and window error.
    for b in [.125,.03125,.0078125]:
        x=np.linspace(0,1,2**16+1)
        dx=x[1]
        w=np.sin(pi/2*np.minimum(np.minimum(x,1-x)/b,1))/sqrt(1-b)
        a=w*w
        F=np.r_[0,np.cumsum((a[:-1]+a[1:])*dx/2)]
        close(F[-1],1)
        assert max(abs(F-x))<2*b
        assert np.trapezoid(a**3,x)<1+4*b
        assert np.trapezoid(np.gradient(w,dx)**2,x)<4/b
        for k in range(1,9):
            val=a*np.exp(2j*pi*k*F)
            assert abs(np.trapezoid(val,x))<2e-8
            err=sqrt(np.trapezoid(abs(val-np.exp(2j*pi*k*x))**2,x))
            assert err<=4*sqrt(b)+2*pi*k*2*b
    print("Dirichlet ramp and Fourier tests passed")
if __name__=="__main__":
    concentration()
    matrix_tests()
    flat_test()
    discretization()
    warp_test()

