"""Tests for the sector argument. The proofs use estimates uniform as sigma tends to 0.
Small sizes here are only numerical checks."""
import numpy as np
import scipy.linalg as la
from numpy import pi
rng=np.random.default_rng(311)
def grid(n):
    a=2*pi*np.arange(n)/n
    return np.c_[np.cos(a),np.sin(a)]
def count():
    local=0.;near=0.;far=0.;phase=0.
    for n in [64,128,256,512]:
        sig=2*pi/n
        a=grid(n)
        for q0 in [sig/8,sig,3*sig,.5,.97,1.1,1.5,1.9,1.99,2.,2.+sig]:
            for beta in [0,.3,2.222]:
                q=q0*np.array([np.cos(beta),np.sin(beta)])
                dz=np.sqrt(np.sum((a[:,None,:]-a[None,:,:]-q)**2,axis=-1))
                ii,jj=np.where(dz<=5*sig)
                if q0<=1:
                    for h in [q0*sig,5*q0*sig,25*sig*sig,3*sig]:
                        ok=abs(2*(a[ii]@q)-q0*q0)<=2*h
                        local=max(local,float(np.sum(ok)/(1+h/(q0*sig))))
                if q0>=1:
                    sin=np.abs(a[ii,0]*a[jj,1]-a[ii,1]*a[jj,0])
                    near=max(near,float(np.sum(sin<=sig)))
                    far=max(far,float(sig*np.sum(1./sin[sin>sig])/np.log(2/sig)))
        for q0 in [1.e-9,.02*sig,sig,2*sig]:
            for beta in [0,.314,.69]:
                e=np.array([np.cos(beta),np.sin(beta)])
                for t in [1.,1./sig,1./sig**2,16./sig**2]:
                    v=abs(np.sinc(t*q0*(a@e)/pi))*t
                    r=sig*np.sum((q0*v)**2)
                    b=sig*t+sig**3*t*t
                    phase=max(phase,float(r/b))
    print('near-forward count ratio, far nearly parallel count and harmonic sum, phase factor',local,near,far,phase)
    assert local<5000 and near<5000 and far<5000 and phase<5000
def rank():
    # Physical dimension r, auxiliary dimension n. Verify the resolvent identity
    # and that a nontrivial low compression forces sufficiently large rank.
    for n,r in [(9,5),(16,10),(60,30)]:
        for _ in range(10):
            T=la.qr(rng.normal(size=(n,r)),mode='economic')[0].T
            F=T.T@T
            a=rng.uniform(-10.,10.,n);a[:n//3]*=.05
            W=1/np.sqrt(1+abs(a))
            P=np.diag((abs(a)<=1).astype(float))
            V=la.qr(rng.normal(size=(r,r)))[0]
            H=V@np.diag(5000*rng.choice([-1.,1.],r))@V.T
            K=W[:,None]*((T.T@H-a[:,None]*T.T)@T)*W[None,:]
            Z=(T.T@la.inv(H)@T@P)/W[:,None]
            assert np.max(abs((np.diag(a*W**2)+K)@Z-W[:,None]*F@P))<1.e-11
            assert np.count_nonzero(la.eigvalsh(P@F@P)>.1)<=np.count_nonzero(la.svdvals(K)>.005)
    print('Resolvent and exceptional-rank checks passed.')
def phase_action():
    # Exact multiplication by exp(i b sin(x)) conjugating the one-way derivative
    # on a long finite Fourier list, tested on its central indices.
    n=101
    p=np.arange(n)-n//2
    V=.38*(np.eye(n,k=1)+np.eye(n,k=-1))
    D=np.diag(2*p-2.)
    phi=2*pi*np.arange(n)/n
    F=np.exp(1j*phi[:,None]*p)/np.sqrt(n)
    err=0.
    for t in [.03,.3,2.,4.]:
        phase=.38*(np.sin(phi+2*t)-np.sin(phi))
        U=(F.conj().T@(np.exp(1j*phase)[:,None]*F))*np.exp(1j*t*np.diag(D))[None,:]
        err=max(err,float(abs((U-la.expm(1j*t*(D+V)))[:,30:70]).max()))
        n0=1.
        m0=.81
        A=la.expm(1j*t*(n0*D+V));B=la.expm(1j*t*(m0*D+V))
        A0=la.expm(1j*t*n0*D);B0=la.expm(1j*t*m0*D)
        C=A0.conj().T@A;E=B0.conj().T@B
        ref=F.conj().T@(np.exp(1j*phase*.9)[:,None]*F)
        L=np.diag(np.exp(-(p-3)**2/6));R=np.diag(np.exp(-(p+2)**2/6))
        f=F.conj().T@(np.cos(4*phi)[:,None]*F)
        term=A@(L@f@R)@B.conj().T-A0@(L@f@R)@B0.conj().T
        rep=A0@((C@L-L@ref)@f@R@E.conj().T+L@ref@f@(R@E.conj().T-ref.conj().T@R))@B0.conj().T
        assert la.norm(term-rep)<1.e-11
    assert err<1.e-10
    print('One-way phase action max error',err,'and common-phase subtraction passed.')
def kernel():
    # Integrate the 2-D Gaussian-kernel bounds by quadrature.
    x=np.linspace(-8,8,241);dx=x[1]-x[0]
    for sig in [.02,.08,.17]:
        p=sig**2*np.exp(-x[:,None]**2-x[None,:]**2)
        b=np.sum(np.sum(p,axis=0)**2)*(dx/sig)**3
        assert 1.<b/sig<10.
    for t in [.3,2.,4.,15.]:
        for n in [64,128]:
            sig=2*pi/n
            ang=2*pi*np.arange(n)/n
            # phi_n(t,x) for a single Fourier component, compare angular neighbors
            q=1.5*sig
            ph=t*np.sinc(t*q*np.cos(ang)/pi)*np.exp(1j*t*q*np.cos(ang))
            for j in [1,2,3,4]:
                Q=j*sig
                avg=sig*np.sum(abs(np.roll(ph,j)-ph)**2)
                assert avg<200*Q**2*sig*t**3
    print('Kernel scales and angle variation passed.')
if __name__=='__main__':
    count()
    rank()
    phase_action()
    kernel()

