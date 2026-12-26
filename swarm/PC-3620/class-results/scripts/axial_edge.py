"""Noncommuting spectral projections at an endpoint of a tangency curve."""
from axial_phase import np,op,norm
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss
def one(d,sign):
    # small z, large z', variables already rescaled. This test uses
    # axial supports and secant parameters larger than the proof.
    rng=np.random.default_rng(230)
    l,r=np.arange(-.1,.101,.035),sign*np.arange(.47,.98,.08)
    n,m=len(l),len(r)
    Q=4-d**2
    def B(z):
        v=rng.normal(size=(len(z),2))+1j*rng.normal(size=(len(z),2))
        u=v@v.conjugate().T
        return .007*u/op(u)
    U,V=B(l),B(r)
    def matrix(x):
        X=np.diag((l+x)**2)+U
        Z=np.diag((r+x)**2)+V
        E,F=np.kron(X,np.eye(m)),np.kron(np.eye(n),Z)
        return Q*.25*np.eye(n*m)-.5*Q*(E+F)-.25*d*d*(E-F)@(E-F)
    xx,w=leggauss(150)
    eta=.017
    slope=(matrix(eta)-matrix(-eta))/(2*eta)
    base=matrix(0)
    quad=(matrix(eta)+matrix(-eta)-2*base)/(2*eta**2)
    lam=eigh(-sign*slope,eigvals_only=True)
    err=2*eta*op(quad)
    assert err<lam.min()/2
    assert op(matrix(.013)-base-.013*slope-.013**2*quad)<1.e-12
    h=np.zeros_like(base)
    zeta=.008
    for x,ww in zip(xx,w):
        a,u=eigh(matrix(eta*x))
        h+=ww*eta*(u*(zeta**2/(a*a+zeta*zeta)))@u.conjugate().T
    print('d',d,'sign',sign,'min velocity',round(lam.min(),4),'secant error',round(err,4),'integral/(pi*s)',round(op(h)/(np.pi*zeta),4))
    assert op(h)/(np.pi*zeta)<1./(lam.min()-err)
def edge():
    d=.022;Q=4-d*d
    e=np.arange(-.0002,.011,.00001)
    f=.5-e
    for scale in (1.e-4,-1.e-4):
        t=scale/2
        for _ in range(4):
            f+=(Q*(.25-.5*(e+f))-.25*d*d*(e-f)**2-t)/(.5*Q-.5*d*d*(e-f))
        assert f.min()>.48 and f.max()<.51
    # An exact estimate of a joint spectral buffer for the transformed edges
    # in the presence of a gap of r between a tested and reference window.
    rng=np.random.default_rng(4863)
    n=150
    c=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    c=(c+c.conjugate().T)*.5
    scale=1.e-5/op(c)
    a=np.linspace(-2,2,n)
    b,T=eigh(np.diag(a)+c*scale)
    main=abs(a)<.1
    out=abs(b)>.15
    leak=op(T[main][:,out])
    print('near-projector leakage %.4g bound %.4g'%(leak,2*scale*op(c)/.05))
    assert leak<=2*scale*op(c)/.05
if __name__=='__main__':
    for d in [.005,.05]:
        for sign in [-1,1]:one(d,sign)
    edge()
    print('PASS')

def reconstruction():
    # A close frame with small couplings between neighboring energies.
    # The frame only covers an intermediate band.
    n=360
    a=np.linspace(0,1,n)
    p=( (a>.1)&(a<.85) )*1.
    K=np.diag(p)+.004*np.diag(p[:-1]*p[1:],1)+.002*np.diag(p[:-1]*p[1:],-1)
    H=np.diag(a)
    D=np.eye(n)-K@K.T
    S=(abs(a-.4)<.08)
    Q=(abs(a-.4)<.13)
    P=np.eye(n)[S,:]
    W=P.copy()
    L=0.
    for _ in range(9):
        L=L+W@K[:,Q]
        W=W@D
    err=op(P-L@K[:,Q].T)
    out=np.linalg.norm(P@K[:,Q]@K[:,Q].T-P,2)
    graph=op(H@K-K@H)
    assert err<1.e-13 and op(L)<2
    print('single reconstruction error %.4g iterated %.4g graph %.4g'%(out,err,graph))
if __name__=='__main__':
    reconstruction()
    print('PASS nested reconstruction')
