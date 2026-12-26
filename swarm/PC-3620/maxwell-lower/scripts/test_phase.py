"""Small tests of Fourier packets, sign selection and the Dirac comparison."""
import numpy as np
from math import comb
from scipy.linalg import norm, inv, eigvalsh
from scipy.integrate import quad
from itertools import product
rng=np.random.default_rng(4002141)

def P(x):
    # integrate t^5(1-t)^5, normalized
    return 2772*sum((-1)**i*comb(5,i)*x**(i+6)/(i+6) for i in range(6))
def eta(x):
    u=np.minimum(1.,abs(x))
    return np.where(u<1,np.cos(P(u)*np.pi/2),0.)
def deta(x):
    u=np.minimum(1.,abs(x))
    return -np.sign(x)*.5*np.pi*np.sin(P(u)*np.pi/2)*2772*u**5*(1-u)**5
def theta(x):
    return eta(np.maximum(abs(x)-1.,0.))

def phase(g,start,delta,signs,derivative=False):
    # return beta, or delta times its derivative
    y=(abs(g)-start)/delta
    J=len(signs)-1
    j=np.floor(y).astype(int).clip(0,J-1)
    prof=deta if derivative else eta
    z=1j**(j%4)*signs[j]*prof(y-j)+1j**((j+1)%4)*signs[j+1]*prof(y-j-1)
    z=np.where(y<0,0 if derivative else signs[0],z)
    z=np.where(y>J,0 if derivative else signs[-1],z)
    return np.where(g>=0,z,(-1 if derivative else 1)*np.conj(z))

def kernel():
    # Test the packet Bessel calculation with L not an integer
    # multiple of the modulation period.
    a=np.linspace(0,1,111)
    assert max(abs(P(a)+P(1-a)-1))<1e-11
    assert max(abs(eta(a)**2+eta(a-1)**2-1))<1e-11
    print('eta slope max, transition partition err',max(abs(deta(a))),
          max(abs(eta(a)**2+eta(a-1)**2-1)))
    L=300.
    h=2*np.pi/L
    delta=.128
    n=np.arange(-250,251)
    g=h*n
    w=rng.normal(size=g.size)+1j*rng.normal(size=g.size)
    w=(w+w[::-1].conjugate())/40
    w[n==0]=0
    g0=.23
    ks=g0+delta*np.arange(-60,61)
    for x in [0.,.317,10.]:
        wg=w*1j*g*np.exp(1j*g*x)
        left=norm(eta((g[None,:]-ks[:,None])/delta)@wg)**2
        # Weighted local average as convolution. Use a long finite integral.
        t=np.arange(-80,80,.01)
        vals=np.concatenate([np.exp(-1j*np.outer(b,g/delta))@wg for b in np.array_split(t,32)])
        right=.01*np.sum(abs(vals)**2/(1+abs(t))**2)
        print("packet square sum / weighted local mean",left/right)
        assert left<1e8*right
        # compare via real kernel at two translates, mild numerical cutoff
        ts=np.arange(0,1,.002)+.001
        K=np.concatenate([np.cos(np.outer(b,ts))@eta(ts) for b in np.array_split(t,20)])*.002/np.pi
        assert np.max(abs(K)*(1+abs(t))**2)<30
        jj=69
        a0=eta((g-ks[jj])/delta)@wg
        b0=.01*np.sum(vals*K*np.exp(1j*ks[jj]*t/delta))
        print('convolution cutoff discrepancy',abs(a0-b0))
        assert abs(a0-b0)<.0001

def entropy():
    n=11
    X=np.array(list(product([-1,1],repeat=n)))
    for rows in [10,31,55]:
        A=rng.normal(size=(n,rows))
        A=A/norm(A,axis=0)
        # small threshold so some quantized numbers are nonzero
        threshold=4.5
        Y=np.floor(X@A/threshold+.5)
        C,I,H=np.unique(Y,axis=0,return_inverse=True,return_counts=True)
        P=H/H.sum()
        u=-np.dot(P,np.log(P))
        # subadditivity of entropy
        E=0
        for col in Y.T:
            pp=np.unique(col,return_counts=True)[1]/len(Y)
            E-=pp@np.log(pp)
        assert u<=E+1e-12 and -np.log(P.max())<=u+1e-12
        idx=(I.ravel()==P.argmax())
        X0=X[idx]
        dist=np.min((n+X0@X0.T)/2)
        assert dist<=4*np.sqrt(n*(u+1))
        # bounded differences estimate for distance to largest bin
        d=np.min((n-X@X0.T)/2,axis=1)
        for t in np.arange(.1,6,.1):
            assert np.mean(d>=np.mean(d)+t)<=np.exp(-t*t/(2*n))
            assert np.mean(d<=np.mean(d)-t)<=np.exp(-t*t/(2*n))
        print("entropy, entropy sum, log inverse probability, remaining signs",u,E,
              -np.log(P.max()),dist)
        i,j=np.unravel_index(np.argmin(X0@X0.T),(len(X0),len(X0)))
        partial=(X0[i]-X0[j])/2
        assert norm(partial@A,np.inf)<=threshold/2
        partial[partial==0]=1.
        assert norm(partial@A,np.inf)<=threshold/2+np.sqrt(dist)
    for t in [20,25,50]:
        # upper bound -p log p <= sqrt(p), tails dominated by first
        logs=np.log(2)/2-.25*t*t*(np.arange(1,11)-.5)**2
        assert np.logaddexp.reduce(logs)+np.log(4)<np.log(100)-t*t/16

def dirac():
    # finite Fourier window, finite but nonperiodic momentum cutoff
    spacing=.009
    q=.021
    p=spacing*np.arange(-135,136)+.0036
    g=np.arange(-270,271)*spacing
    delta=.44
    g0=.17
    signs=rng.choice([-1,1],25)
    b=phase(g,g0,delta,signs)
    assert norm(abs(b)-1,np.inf)<1.e-10 and norm(b-np.conj(b[::-1]))<1e-10
    # additional test of Fourier representation in shift variable
    tt=np.arange(1024)/256
    tt=(tt+2)%4-2
    aux=phase(g[:,None]-delta*tt,g0,delta,signs,True)*theta(tt)
    coeff=np.fft.fft(aux,axis=1)/len(tt)
    ell=np.fft.fftfreq(len(tt))*len(tt)
    assert np.max(abs(coeff)*(1+ell**2))<1.e4
    assert np.max(np.sum(abs(np.diff(coeff,axis=0)),axis=0)*(1+ell**2))<1e6
    err=0
    for t in [-.9999,-.321,.01,.7,1.]:
        v=coeff@np.exp(1j*np.pi*ell*t/2)
        err=max(err,norm(v-phase(g-delta*t,g0,delta,signs,True),np.inf))
    print("modulus error, auxiliary multiplier interpolation",max(abs(b)-1),err)
    assert err<1.e-7
    raw=(rng.normal(size=g.size)+1j*rng.normal(size=g.size))*.00022
    raw+=np.conj(raw[::-1])
    raw[270]=0
    gap0=.567
    raw[abs(abs(g)-2*gap0)<.001]=.028
    idx=np.arange(len(p))[:,None]-np.arange(len(p))[None,:]+270
    W=raw[idx]
    V=W*b[idx]
    H0=np.diag(np.r_[p,-p])
    def mat(W):
        return H0+np.block([[0.*W,1j*W],[-1j*W.conj().T,0.*W]])
    H=mat(W)
    Hnew=mat(V)
    succeeded=False
    for k in [.003,.195,.566,.575]:
        r=q/(k+np.sqrt(q))
        x=p-k
        y=p+k
        a=phase(2*k+x,g0,delta,signs)
        c=phase(2*k-y,g0,delta,signs)/phase(2*k,g0,delta,signs)
        e=phase(2*k+x[:,None]-y,g0,delta,signs)-a[:,None]*c
        err=norm(e-b[idx]+a[:,None]*c,np.inf)
        assert err<1.e-9
        assert np.max(abs(e)-40*np.minimum(abs(x[:,None]),abs(y))/delta)<1.e-9
        # Fundamental theorem of calculus part of the gauge mismatch
        ix=np.where(abs(x)<delta)[0]
        yy,ww=np.polynomial.legendre.leggauss(80)
        trial=np.zeros((ix.size,y.size),complex)
        for z,w in zip((1-yy)/2,ww/2):
            trial+=w*phase(2*k+z*x[ix,None]-y,g0,delta,signs,True)
        trial*=x[ix,None]/delta
        trial+=(1-a[ix,None]/phase(2*k,g0,delta,signs))*phase(2*k-y,g0,delta,signs)
        assert norm(trial-e[ix,:],np.inf)<5.e-6
        zz=np.r_[a,1/c]
        rot=zz[:,None]*H*zz[None,:].conj()
        assert norm(rot-mat(W*a[:,None]*c))<1.e-10
        m=r*2**np.ceil(np.log2(np.maximum(1,abs(np.r_[x,y])/r)))
        R=np.sqrt(m)
        D0=H-k*np.eye(len(H))
        Z=D0/R[:,None]/R
        high=m>5*r
        # Schur complement compressed inverse and block norm estimate
        low=~high
        B=Z[low,:][:,high]
        highinv=inv(Z[high,:][:,high])
        A=Z[low,:][:,low]-B@highinv@B.conj().T
        Zinv=R[:,None]*inv(D0)*R
        assert norm(Zinv[low,:][:,low]-inv(A))<1.e-8
        assert norm(Zinv,2)<=norm(highinv,2)+(1+norm(B,2)*norm(highinv,2))**2*norm(inv(A),2)+1.e-8
        err=norm((rot-Hnew)/R[:,None]/R,2)
        safety=norm(Zinv,2)*err
        dist=np.min(abs(eigvalsh(Hnew)-k))
        print("k, r, weighted error, product, new spectral distance",k,r,err,safety,dist)
        if safety<1:succeeded=True;assert dist>=min(m)*(1-safety)/norm(Zinv,2)-1.e-9
        assert err<100*np.sqrt(q/delta)
    assert succeeded
if __name__=="__main__":
    entropy()
    kernel()
    dirac()
