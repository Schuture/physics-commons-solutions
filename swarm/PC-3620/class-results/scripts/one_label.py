"""Uniform central-label test using first and second resolvent powers."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,solve,inv,eigh,eigvalsh
from scipy.special import roots_legendre
from scipy.integrate import quad_vec
rng=np.random.default_rng(819893)
pi=np.pi
def model(n,a,eta):
    ne=n//2+3
    delta=.00023*a
    F=rng.normal(size=(n+ne,n+ne))+1j*rng.normal(size=(n+ne,n+ne))
    F=F+F.conj().T
    F/=norm(F,2)
    L=rng.uniform(-.00012*a,.00012*a,n)
    L[0]=0.
    V=rng.uniform(1.,2.1,n)
    V[0]=2.
    ext=rng.choice([-1.,1.],ne)*rng.uniform(.06,1.,ne)
    vs=rng.uniform(-1.,1.,ne)
    def C(z):
        A=np.diag(L+V*z+z*z)+delta*F[:n,:n]
        B=delta*F[:n,n:]
        J=np.diag(ext+z*vs+z*z)+delta*F[n:,n:]
        return A-B@solve(J,B.conj().T)
    eye=np.eye(n)
    b=eye[0]
    def G(z,h):
        M=C(z)
        if np.imag(z)>1.e-12:
            w=eigvalsh((M-M.conj().T)/(2j))
            assert w.min()>.7*z.imag
        return solve(M+h*1j*eye,b)[0]
    def real(x):
        w,U=eigh(C(x))
        v=abs(U[0])**2
        g=v/(w*w+eta**2)
        return np.array([eta*g.sum(),2*eta*np.sum(v/(w*w+4*eta**2)),
                          eta**3*np.sum(g/(w*w+eta**2))])*(1-(x/a)**2)
    r=quad_vec(real,-a,a,epsabs=1.e-9,epsrel=1.e-9,points=[0.])[0]
    assert min(r[:2])>1.45 and max(r[:2])<1.7
    assert r[0]-.5*r[1]<=3*r[2] and r[2]>.15
    v,w=roots_legendre(142)
    arc=a*np.exp(1j*(v+1)*pi/2)
    def value(h):
        y=1j*arc*(1-(arc/a)**2)
        err=np.array([G(z,h)-.5/z for z in arc])
        assert max(abs(err*y))<=4*(a+h/a+delta/a)
        return pi/2*(w@(y*(err+.5/arc))).imag
    err=max(abs(value(eta)-r[0]),abs(value(2*eta)-r[1]))
    assert err<2.e-8
    vals=eigh(C(0.))[1]
    sm=1./sum(abs(vals[0])**4)
    print('n %d eta/a %.3g central participation %.4g real integrals'%(
          n,eta/a,sm),np.around(r,7),'arc error %.4g'%err)
def vector():
    n=35
    J=np.eye(n)
    v=np.linspace(1.,0.,n)
    X=np.diag(v)
    E=np.diag(np.ones(n-1),1)
    H=.00007*(E+E.T)+np.diag(np.linspace(-.0006,.0006,n))
    c=norm(H@X-X@H,2)
    eta=32*c
    H=H-.5*eta*J
    for shift in np.linspace(0.,.0007,60):
        R=inv(H+shift*J+1j*eta*J)
        u=R@R[:,0]
        s=norm(u)
        r=norm(R[:,0])/(eta*s)
        if shift==0:print('initial ratio %.5g'%r)
        if r<2.5:break
    H=H+shift*J
    assert r<=4
    assert norm(X@u-u)<=5*c/eta*s
    assert norm(H@X@u)<=(5*eta+c)*s
    print('resolvent ratio %.5g cutoff loss %.5g scaled residual %.5g'%(
          r,norm(X@u-u)/s,norm(H@X@u)/eta/s))
def banded():
    best=0.
    for k in range(800):
        n=24
        f=np.sort(rng.uniform(0.,1.,n))
        tau=10**rng.uniform(-2.,-.3)
        J=f[:,None]-f
        B=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))*(abs(J)<=tau)
        r=norm(J*B,2)/norm(B,2)/tau
        best=max(best,r)
        assert r<=4.
    print('banded commutator ratio %.6g'%best)
if __name__=='__main__':
    for n in [4,13,35]:
        model(n,.001,7.e-8)
        model(n,.0002,3.e-9)
    vector()
    banded()
    print('PASS')
