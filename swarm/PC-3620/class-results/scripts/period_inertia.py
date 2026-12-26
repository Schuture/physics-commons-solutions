"""Small finite Schur complements, count comparison and ball coefficients."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import solve,eigvalsh,eigh,norm,svd
from scipy.integrate import quad
rng=np.random.default_rng(813677)
def nminus(H):
    return (eigvalsh(H)<0).sum()
def schur(H,I):
    J=~I
    x=H[I][:,J]
    return H[I][:,I]-x@solve(H[J][:,J],x.conj().T)
def herm(n):
    v=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    v=v+v.conj().T
    return v/norm(v,2)
def counts():
    for m in [1,2]:
        err=bound=0.
        hit=0
        for _ in range(200):
            n=12
            b=.12
            delta=.009
            p=rng.uniform(.1,2.5,n)
            p[0:4]=1.+rng.normal(size=4)*.002
            p[-3:]=rng.uniform(2.3,3.2,3)
            v=herm(n*(m+int(m==2)))
            if m==2:v=(v+np.eye(len(v)))*.5
            L=np.repeat(p*p-1,m)
            J=(abs(L)<b)
            if m==2:
                L=np.r_[L,-np.ones(n)]
                J=np.r_[J,np.zeros(n,bool)]
            H=np.diag(L)-delta*v
            I=np.repeat(p<2,m)
            if m==2:I=np.r_[I,p<2]
            I2=np.ones(len(L),bool)
            J2=J[I]
            a,b1,b2=schur(H,J),schur(H,I),schur(schur(H,I),J2)
            err=max(err,norm(a-b2,2))
            assert nminus(H)-nminus(b1)==(m-1)*sum(p>=2)
            assert nminus(H)-nminus(a)==np.count_nonzero(L[~J]<0)
            ratio=norm(a-H[J][:,J],2)*b/delta**2
            bound=max(ratio,bound)
            assert ratio<2
            hit+=nminus(a)!=nminus(H[J][:,J])
        print('polarizations',m,'two-step error %.3g max Schur ratio %.4g count changes %d'%(err,bound,hit))
        assert err<1.e-12
def removal():
    mx=0
    for _ in range(2500):
        n=8
        t=rng.uniform(.005,.05)
        D=herm(n)*.18
        a=10**rng.uniform(-2.,0.)
        u=rng.normal(size=n)+1j*rng.normal(size=n)
        H=D+a*np.outer(u,u.conj())/norm(u)**2+.02*herm(n)
        F=H+.5*t*herm(n)
        w,v=eigh(D)
        R=(v/np.sqrt(abs(w)+t))@v.conj().T
        y=svd(R@(H-D)@R,compute_uv=False)
        m=abs(nminus(F)-nminus(D))
        rhs=np.count_nonzero(abs(w)<=4*t)+np.sum(np.minimum(1,16*y*y))
        assert m<=rhs+1.e-10
        if m:mx=max(mx,m/rhs)
    print('rank plus weighted count ratio %.6g'%mx)
def ball():
    def c(x):
        return (np.sin(x)/x-np.cos(x))/x**2
    for r in (1.4,2.,8.34,15.37,90.5):
        b=quad(lambda z: np.pi*(1-z*z)*np.cos(r*z),-1.,1.,epsabs=1.e-12,limit=200)[0]
        assert abs(4*np.pi*c(r)-b)<1.e-11
    # choose a multiple giving R>=10 and then possibly double
    z=np.geomspace(np.pi/2,1.e9,100000)
    a=np.ceil(10./z)*z
    b=np.where(abs(np.cos(a))>=.5,a,2*a)
    val=np.abs(c(b))*z*z*4*np.pi
    print('minimum scaled coefficient for a selected multiple %.6g'%min(val))
    assert np.min(val)>.005
    assert max(b/z)<16.1
    for dim in [2,3]:
        # Unfold a cubic example. Numerical sum over sections vs ball formula
        L=2.37
        p=np.arange(-4,5)/L
        r=2*np.pi*L
        def plain(x):
            return np.pi*np.sum(np.maximum(0.,1.-(p+x)**2))
        b=quad(lambda x: plain(x)*np.cos(r*x),-.5/L,.5/L,
               points=[1.-2./L,-1.+2./L],epsabs=1.e-12)[0]
        assert abs(b-4*np.pi*c(r))<1.e-11
    print('cubic reciprocal cell integrated section %.10g analytic %.10g'%(b,4*np.pi*c(r)))
def powers():
    # detuning and propagation optimization, divide by the claimed rate
    mx=0.
    for d in np.geomspace(1.e-20,1.e-4,60):
        a=d**.75
        for Z in np.linspace(0,1,83):
            rho=d**1.25
            t=d*d+d**1.625*Z
            K=max(1,rho/t,1/(np.sqrt(a)*max(Z,np.sqrt(a))))
            u=(d*d/t)*(1+1/(a*K)+K*Z**2)
            mx=max(u,mx)
            assert u<=5
    print('largest normalized error sum %.6g'%mx)
if __name__=='__main__':
    counts()
    removal()
    ball()
    powers()
    print('PASS')
