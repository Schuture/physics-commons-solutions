"""Rotation and plane-wave identities in the independent spectral argument."""
from spin import *
from scipy.linalg import expm
from scipy.integrate import quad
from math import pi

sigma=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
rng=np.random.default_rng(53659)

def rotations():
    def U(t,n): return np.cos(t/2)*np.eye(2)-1j*np.sin(t/2)*np.einsum('a,aij->ij',n,sigma)
    for t in [.3,.01,.0001]:
        errs=[]
        for g in np.linspace(-1,1,101):
            m=np.tan(t*g/4)/np.tan(t/2)
            n1=np.array([np.sqrt(1-m*m),0,m])
            R=U(t*g,[0,0,1])@U(t,n1).conj().T
            n2=np.array([np.trace(R@s).imag for s in sigma])/(-2*np.sin(t/2))
            assert abs(np.linalg.norm(n2)-1)<1e-10
            assert n2[0]<-.7
            errs.append(opnorm(U(t,n2)@U(t,n1)-U(t*g,[0,0,1])))
        print(f't={t:.4f} two fixed-angle rotations, max error={max(errs):.3g}')
        assert max(errs)<1e-10
    U0=U(.57,[1,0,0])
    for n in [4,6,8]:
        g=marshall(n)
        U=1/(1.5**n)*T(n)
        # Undo Marshall and test rotation invariance of the even powers.
        R=U@U
        v=np.array([[1.]])
        for _ in range(n): v=np.kron(v,U0)
        R=R*g[:,None]*g[None,:]
        assert opnorm(v@R-R@v)<1e-10
        h=H(n).toarray()
        a=np.arange(n)*2*pi/n
        errs=[]
        for d in [-1,0,1]:
            f=d*a+.45*np.sin(a)
            y=(bits(n)-.5)@f
            r=np.exp(1j*y)
            A=h*r[None,:]*r[:,None].conj()
            upper=np.sum(np.diff(np.r_[f,2*pi*d])**2)/2
            errs.append(np.linalg.eigvalsh(A+A.conj()-2*h)[-1]/upper)
        assert max(errs)<1+1e-12
        print(f'N={n}   max symmetric energy ratio {max(errs):.9f}')

def plane():
    # Fourier convention of D.1, a Gaussian with mean 2pi, translated b
    p=np.arange(0.000025,6,.00005)
    w=2*pi*p
    a=2*pi*np.exp(-pi*pi*p*p)
    b=4*pi*np.cos(2*pi*p*.27)*np.exp(-pi*pi*p*p*.85)
    def J(t,a,b):
        return 2*np.sum(np.sin(t*w)/w*a*b)*.00005
    # Group law W(u)W(v) = exp(-i Im<u,v>) W(u+v).
    def form(x,y):
        return -2*np.sum((x.conj()*y).imag/(4*pi*w))*.00005
    for t in [-.53,.21,.37]:
        z=(np.exp(1j*t*w)-1)*a
        u=z.conj()
        comm=2*form(z,b)
        assert abs(comm-J(t,a,b)/(2*pi))<1e-9
        # Z(t) V Z(-t) V = scalar * V(2 C_t a)
        chi=2*form(a,u)+form(z,u)
        assert abs(chi-J(2*t,a,a)/(4*pi))<1e-9
        assert np.max(abs(z+u+2*a-2*a*np.cos(t*w)))<1e-9
        print(f't={t:+.2f} commutation angle {comm:+.8f}, wave angle {chi:+.8f}')
    # h_l(x) scales the opposite charge; variance of its spatial second difference.
    x0=1
    for R in [2,8,32]:
        defect=2*(1-np.cos(.37*w))*2*pi*np.exp(-pi*pi*p*p*R*R)
        val=2*np.sum(defect**2/(4*pi*w))*.00005
        assert val<x0
        x0=val
        print(f'R={R:2d}   squared norm remote spatial correction {val:.5g}')

def circle():
    # exact rotor identities on the indicated modes, no wrapping
    for t,s in [(.05,.07),(.15,-.16),(.3,.2)]:
        for j in range(-4,5):
            def U(a,j):
                return np.exp(1j*pi*a*(2*j+1))
            lhs=U(t+s,j+1)*U(t-s,j)
            rhs=np.exp(2j*pi*s)*U(t,j+1)*U(t,j)
            assert abs(lhs-rhs)<1e-10
            lhs=U(t,j+1)*U(s,j)
            rhs=np.exp(2j*pi*(t-s))*U(s,j+1)*U(t,j)
            assert abs(lhs-rhs)<1e-10
    # oscillator Weyl products tested on 3 lowest states of a large truncation
    n=32
    a=np.diag(np.sqrt(np.arange(1,n)),1)
    Q=(a+a.T)/np.sqrt(2)
    P=(a-a.T)/np.sqrt(2)/1j
    W=lambda x,y:expm(1j*(x*Q+y*P))
    low=np.eye(n)[:,:3]
    errs=[]
    for _ in range(15):
        t,s,x,y=rng.uniform(-1,1,size=4)
        X=lambda t,x: W(x*np.cos(t),x*np.sin(t))
        C=X(t,x)@X(s,y)-np.exp(1j*x*y*np.sin(t-s))*X(s,y)@X(t,x)
        errs.append(np.linalg.norm(C@low))
        C=X(t+s,x)@X(t-s,x)-np.exp(.5j*x*x*np.sin(2*s))*X(t,2*x*np.cos(s))
        errs.append(np.linalg.norm(C@low))
    assert max(errs)<1e-8
    print(f'circle rotor and oscillators, max low-mode residual {max(errs):.3g}')
    # Gaussian integration for the Weyl vacuum projection via phase averaging
    from numpy.polynomial.laguerre import laggauss
    x,w=laggauss(50)
    diag=np.array([np.diag(W(2*np.sqrt(z),0)).real for z in x])
    d=w@diag*2
    err=np.linalg.norm(d[:3]-[1,0,0])
    print(f'oscillator Gaussian projection low-mode error {err:.3g}')
    assert err<1e-8
    # chiral factor flip maps half-sum, half-difference to negative interchange.
    for k,j in product_labels():
        a,b=(k+j)/2,(k-j)/2
        assert (b-a,-a-b)==(-j,-k)
def product_labels():
    for k in range(-5,6):
        for j in range(-5,6): yield k,j

if __name__=='__main__':
    rotations()
    plane()
    circle()
    print("PASS")
