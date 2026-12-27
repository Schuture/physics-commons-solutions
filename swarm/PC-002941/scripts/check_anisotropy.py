"""Sections 47–49. Auxiliary tests of the anisotropic Maxwell estimates.
All matrices are small analytic or sampled-direction models.
"""
import numpy as np
from scipy.integrate import quad_vec
from numpy.linalg import norm
from scipy.linalg import expm
rng=np.random.default_rng(472941)
def unit(d,n):
    g=rng.normal(size=(n,d))
    return g/norm(g,axis=1)[:,None]

def tests(d):
    H=np.diag([.91,1.04,1.14][:d])
    Hm=np.diag(np.diag(H)**-.5)
    I=np.eye(d)
    rho=.96
    w=unit(d,20000)
    u=w[:,:,None];ut=w[:,None,:]
    J=u@ut; T=I-J
    W=H-H@J@H/(ut@H@u)
    L=I-J@H/(ut@H@u)
    a,V=np.linalg.eigh(W); a=a[:,1:];V=V[:,:,1:]
    r0=np.sqrt(a*rho)
    R=T*1.24**2-rho*H-.001j*H
    denom=1.24**2-(rho+.001j)*a
    M=L@V
    S=(M/denom[:,None,:])@M.swapaxes(-1,-2)-J/((rho+.001j)*(ut@H@u))
    err=np.max(np.abs(S@R-I))
    assert err<1.e-12
    v,B=np.linalg.eigh(Hm@T@Hm)
    first=v[:,1:]
    E=T@Hm@B[:,:,1:]/np.sqrt(first[:,None,:])
    gram=np.max(np.abs(E.swapaxes(1,2)@E-np.eye(d-1)))
    inverse=np.max(abs(first-1/a[:,::-1]))
    print('d, longitudinal inverse error, frame error, inverse root error',d,err,gram,inverse)
    assert max(gram,inverse)<2.e-11
    # The integrated radiation is positive for nonsingular fluctuation input.
    U=(M*(r0**(d-2))[:,None,:])@M.swapaxes(1,2)
    F=np.diag(np.arange(1,d+1))
    cov=F@np.mean(U,axis=0)@F
    print('  angular response min eigenvalue',np.linalg.eigvalsh(cov)[0])
    assert np.linalg.eigvalsh(cov)[0]>.1
    # Geometry of crossing shell constraints, including sign changes.
    m=len(w)//2
    for y in [np.zeros(d),np.eye(d)[-1],np.eye(d)[0]*2,rng.normal(size=d)*.42]:
        minerr=np.inf
        poly=np.ones(m)
        for sign1 in [1,-1]:
            for sign2 in [1,-1]:
                for i in range(d-1):
                    for j in range(d-1):
                        z=y+sign1*w[:m]*r0[:m,i,None]+sign2*w[m:]*r0[m:,j,None]
                        Q=I*(z*z).sum(-1)[:,None,None]-z[:,:,None]*z[:,None,:]-rho*H
                        val=abs(np.linalg.det(Q))
                        poly*=val
                        minerr=np.minimum(minerr,val)
        sizes=np.array([np.mean(minerr<r) for r in [.04,.004,.0004]])
        print('  shift',y.round(3),'fractions in three determinant bins',sizes,'median log product',np.log(np.median(poly)))
        assert sizes[0]<.56 and sizes[2]<.16 and np.median(poly)>0
    # Bound for a far-cell truncated mixed multiplier K and its resolvent.
    # Exact site interpolation at three p values is exercised in check_periodic.
    # Test non-commutation in the two endpoint factors.
    C=H-I
    K=.1j*I+.9*J[:4]
    Du=np.linalg.inv(I+K@C)
    Dv=np.linalg.inv(I+K.conj()@C)
    inc=np.diag(np.arange(d)+.13)+.09
    h=1.e-6
    delta=((I+inc*h+C-I)@np.linalg.inv(I+K@(C+inc*h))-C@Du)/h
    err=np.max(abs(delta-Dv.conj().swapaxes(-1,-2)@inc@Du))
    print('  two-sided static differential error',err)
    assert err<2.e-5

def nonnormal():
    # Matrix inverse on radial shells with order-one splitting.
    I=np.eye(2)
    W=np.diag([.82,1.18])
    A=np.array([[.23,.14],[.14,-.08]])
    B=np.array([[.03,-.11j],[.11j,.17]])
    C=np.array([[.033+.041j,.07+.02j],[.07+.02j,.02+.13j]])
    val=1j*np.pi*I+np.diag(np.log((1.6-np.diag(W))/(np.diag(W)-.4)))
    for h in [.075,.018,.003]:
        damp=h**3
        def F(s):
            R=np.linalg.inv(s*I-W+h*(A+s*B)-1j*damp*W-damp*C)
            return np.r_[R.ravel(),norm(R),damp*norm(R)**2]
        ans,_=quad_vec(F,.4,1.6,epsabs=1.e-7,epsrel=1.e-7,limit=2000,
                        points=[.82,1.18])
        err=norm(ans[:4].reshape(2,2)-val)
        print('  split radial h, log-normalized L1, L2^2 times width, error',h,
              ans[-2].real/(1+abs(np.log(damp))),ans[-1].real,err)
        assert ans[-1].real<9 and err<8*h
    c=np.linalg.eigvalsh((C-C.conj().T)/2j)[0]
    for u in [0,.2,3,15]:
        A0=expm(-1j*(W-C)*u/np.sqrt(.87))
        print('  two-mode interaction T, norm, bound',u,norm(A0,2),np.exp(-c*u/np.sqrt(.87)))
        assert norm(A0,2)<=np.exp(-c*u/np.sqrt(.87))+1.e-12
for d in [2,3]:tests(d)
nonnormal()
