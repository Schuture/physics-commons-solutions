"""Section 4F. A narrow second-order Bragg gap tests the distributional coefficient."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm,expm_frechet,norm
from scipy.optimize import brentq
from stealth import lattice,cells,C,Ci,pY,monodromy,pi
rng=np.random.default_rng(552941)
def periodic():
    n=9
    a=rng.uniform(.01,.02,n)
    c=lattice(a)
    k0=pi/n
    t,w=leggauss(240)
    print('period, unperturbed Bragg wavenumber',n,k0)
    for b in [0.,.01]:
        B=pY(a,c,b,k0)
        f2=2*np.mean(B*np.exp(-2j*k0*np.arange(n)))
        peak=pi*abs(f2)**2/(8*k0**2)
        print('b, |square coefficient|, predicted integrated amplitude per W0^4',b,abs(f2),peak)
        for W0 in [1.e-2,2.5e-3,6.25e-4,1.5625e-4]:
            W0=W0 if b==0 else -W0
            lam=-W0/(b*k0**2) if b else 0
            def ab(k):
                z=k*k
                M=cells(a,c,b,z,-lam*b*z if b else W0,k)
                T=Ci@monodromy(M)@C
                return T[0,0].imag,abs(T[0,1])
            def root(k,sgn):
                h,v=ab(k)
                return h+sgn*v
            left,right=sorted([brentq(lambda k:root(k,s),k0-.09,k0+.09,xtol=1.e-15) for s in (1,-1)])
            x=left+(t+1)*(right-left)/2.
            im,beta=np.array([ab(k) for k in x]).T
            area=w@np.arcsinh(np.sqrt(np.maximum(0.,beta**2-im**2)))*(right-left)/(2*n)
            ratio=area/(peak*W0**4)
            print(f' W0={W0:.6g} width {right-left:.4g}, area {area:.7g}, ratio {ratio:.8f}')
        assert abs(ratio-1.)<.012
def gauges():
    n=np.array([[1,1],[-1,-1]],dtype=complex)
    X=np.array([[0,1],[1,0]],dtype=complex)
    J=np.diag([1.,-1.])
    U=n/(2j)
    for z in [.25+.13j,.027+.002j,.003+.002j]:
        # A smooth primitive with spectral gap. Gauge identities use arbitrary real F,F'.
        k=z-.013*z
        W=-.03*z*z
        eps=W*W/z
        error1=0.;error2=0.
        for x in np.linspace(0,1,20):
            d=np.array([2,-2,5,-5])
            a=np.array([.15+.3j,.15-.3j,-.04j,.04j])
            pr=a*np.exp(1j*d*x)
            F=pr.sum()
            D=(1j*d)@pr
            Y=np.eye(2)+W/z*U*F
            A=1j*z*J+W/z*U*D
            B=1j*z*J+W*X*F+.5j*eps*n*F**2
            E=norm(A@Y-W/z*U*D-Y@B)
            error1=max(E,error1)
            g=(pr/(1j*d-2j*z)).sum();h=(pr/(1j*d+2j*z)).sum()
            V=np.array([[0.,g],[h,0.]])
            Vp=1j*z*(J@V-V@J)+X*F
            T,Tp=expm_frechet(W*V,W*Vp)
            Z=np.linalg.solve(T,B@T-Tp)
            rem=Z[0,1]-.5j*eps*F**2
            error2=max(error2,abs(rem/(eps*W)))
            assert norm(Z-1j*z*J)<20*abs(eps)
            assert abs(rem/(eps*W))<20.
        print('p, first identity residual, second normalized remainder',z,error1,error2)
        assert error1<2.e-15
    # Flux and projective bound
    for _ in range(500):
        z=rng.uniform(.1,1)+1j*rng.random()
        u=rng.normal(size=2)+1j*rng.normal(size=2)
        v=np.array([u.sum(),1j*z*(u[0]-u[1])])
        F=(v[0].conj()*v[1]).imag
        assert F>=-abs(z)**2/z.real*abs(u[1])**2-1.e-10
        if F<0:assert abs(u[0])<=(2+2*abs(z)/z.real)*abs(u[1])
    print('flux inequalities passed')
def boundary():
    # Test the Laplacian pairing - integral g Delta(test) at a variety of pole heights
    t,w=leggauss(160)
    y,a=leggauss(180)
    y=(y+1)/2;a=a/2
    P=np.polynomial.Polynomial([1,0,-1])**9
    # Phi=(yP-y^3 P''/6+y^5 P''''/120)*(1-y^6)^3
    Y=np.polynomial.Polynomial([0.,1.])
    Phi=[(1-Y**6)**3*f for f in (Y,-Y**3/6,Y**5/120)]
    D=sum(np.outer(Q(y),P.deriv(2*j+2)(t))+np.outer(Q.deriv(2)(y),P.deriv(2*j)(t)) for j,Q in enumerate(Phi))
    from scipy.integrate import quad
    for r in [.3,.1,.035,.011]:
        G=lambda z: (1j/(z-.13+1j*r)).real
        val=quad(lambda x:G(x)*P(x),-1,1,epsabs=1.e-11,points=[.13])[0]
        chk=-a@(D*G(t[None,:]+1j*y[:,None]))@w
        err=abs(val-chk)
        print('pole width, real integral, harmonic pairing, error',r,val,chk,err)
        assert err<2.e-6
if __name__=='__main__':
    periodic()
    gauges()
    boundary()
    print('all universal checks passed')
