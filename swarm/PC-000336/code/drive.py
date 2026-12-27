"""Finite-time excitation. Independent tests of the bounds in drive.md."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, norm, eigh
from scipy.interpolate import BSpline
rng= np.random.default_rng(231)
pi=np.pi
def checks_filter():
    # Work in x=T*xi. K proportional to sinc(pi x)^(2M)
    for m in [1,2,4,8,16]:
        spl=BSpline.basis_element(np.arange(2*m+1),extrapolate=False)
        z=spl(m)
        def kern(x):return np.sinc(x)**(2*m)
        mass=sum(quad(kern,r,r+1)[0] for r in range(50))*2
        tail=sum(quad(kern,r,r+1)[0] for r in range(4,50))*2
        tmaj=2*4**(1-2*m)/((2*m-1)*pi**(2*m))
        assert z>1/(4*m)
        assert tmaj/z<np.exp(-2*m)
        assert 0<tail<tmaj and -1e-14<=z-mass<=1e-14+2*50**(1-2*m)/((2*m-1)*pi**(2*m))
        # T=16, d=1 and halfwidth=3/4 in spectral variable
        def multiplier(lam):
            g=lambda t:1.5*np.sinc(1.5*16*t)*np.cos(2*pi*16*t*lam)*spl(t+m)/z
            return 32*sum(quad(g,r,r+1,epsabs=1e-14,points=r+np.arange(1,32)/32,limit=200)[0] for r in range(m))
        mm=[multiplier(lam) for lam in (0.,.25,.5,.75,1.,1.25)]
        for i,l in enumerate([0.,.25,.5,.75,1.,1.25]):
            q=quad(kern,16*(l-.75),16*(l+.75),epsabs=1e-13,epsrel=2e-14,
                   points=np.arange(int(16*(l-.75)),int(16*(l+.75))+1),limit=200)[0]/z
            assert abs(mm[i]-q)<5e-13,(m,i,mm[i],q)
            assert -1e-12<=q<=1+1e-12
            if l<=.5:assert q>1-np.exp(-2*m)-1e-12
            if l>=1:assert q<np.exp(-2*m)+1e-12
        l1=lambda t: abs(1.5*np.sinc(1.5*16*t)*spl(t+m)/z)
        total=32*sum(quad(l1,r,r+1,points=np.arange(1,24)/24+r)[0] for r in range(m))
        assert total<4+2*np.log(2+1024*m)
        print('M, Z, tail mass 4 to 50, multiplier, L1',
              m,z,tail/z,np.array(mm),total)
def checks_drive():
    # Hermitian first-order pencil and its two signs.
    X=rng.normal(size=(9,9))
    Z=np.zeros_like(X)
    H=1j*np.block([[Z,X],[-X.T,Z]])
    L,U=eigh(H)
    M=U[:,12]
    S=np.r_[np.ones(9),-np.ones(9)]
    assert norm(H@(S*M)+L[12]*S*M)<1e-12
    f=L[12]
    j=(M-S*M)
    assert norm(j[:9])==0
    t=(np.arange(100)+.5)/100/f
    out=sum(expm(2j*pi*s*H)@j*np.exp(-2j*pi*s*f)/len(t) for s in t)
    print('one-period electric excitation error',norm(out-M))
    assert norm(out-M)<1e-12
    # Perturb exterior boundary freely. Compare on the entire Hilbert space.
    n=19
    q=np.arange(n)
    b=rng.normal(size=n-1)*.45
    K=np.diag(b,1)+np.diag(b,-1)+np.diag(rng.normal(size=n))
    K[:5,:5]+=np.eye(5)*3
    _,V=eigh(K)
    u=V[:,-1]
    cut=np.where(q<10,1.,0.)
    delta=norm((1-cut)*u)
    cost=norm((K*cut[None,:]-cut[:,None]*K)@u)
    worst=0
    damp=0
    for _ in range(100):
        W=rng.normal(size=(7,7))
        K1=1j*K.copy()
        K1[12:,12:]+=1j*(W+W.T)-W@W.T
        t=rng.uniform(0,8)
        a=expm(t*K1)@u
        h=norm(a-cut*(expm(t*1j*K)@u))/(delta+t*cost)
        assert h<1+1e-6
        worst=max(h,worst)
        loss=.02*rng.random(n)
        r=norm(a-expm(t*(K1-np.diag(loss)))@u)/(t*max(loss))
        assert r<1+1e-6
        damp=max(damp,r)
    print('exterior cutoff error and extra loss ratios',worst,damp)
def scales():
    for n in (10000,16000,65536,1000000):
        # Via logs base 2, sigma=d/2^60
        sd=40+10*math.log2(n)
        a=sd+86+103/200*n
        assert sd>100 and 1000*2**sd>1e25
        assert a<=.56*n
        assert 500*2**sd*999/2>100*n+3*a+3*(n+60)+40
        assert 2**(21)>100*1024
        phase=(1-2**-10-6/n)**2*(1-2**-10-6/n-1/400)
        assert phase>.992
        print('n, lower log2 sigma*A, core probability lower',n,sd,phase)
if __name__=='__main__':
    checks_filter()
    checks_drive()
    scales()
