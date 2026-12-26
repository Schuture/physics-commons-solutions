"""Numerical tests for the Fourier obstruction. No result uses the samples."""
import numpy as np
from itertools import product

pi = np.pi
rng = np.random.default_rng(75501)
angles = np.arange(2**16)*(2*pi/2**16)+2.48e-6
directions = np.array([np.cos(angles),np.sin(angles)]).T
print("1. arcsine bound and truncated expectations")
worst = worstmean = 0.
for r in [1e-12,0.01,0.6,1.,1.95,2.,2.0001,2.2,100.]:
    D = np.abs(r+2*directions[:,0])
    for eps in np.geomspace(1.e-5,3.,40):
        prob = (D < eps).mean()
        worst = max(worst,prob/np.sqrt(eps/2))
        assert prob <= np.sqrt(eps/2)+3./len(D)
        mean = np.minimum(1/D,1/eps).mean()
        worstmean = max(worstmean,mean/np.sqrt(2/eps))
        assert mean <= np.sqrt(2/eps)+3./len(D)/eps
print("max ratios for bad fraction, truncated mean:",worst,worstmean)

print("2. first-order uniformity (tiny and huge frequencies included)")
maxratio = maxfrac = maxinv = 0
for m in [2,3,4,6,8,10]:
    for run in range(12):
        Q = rng.normal(size=(m,2))
        Q /= np.linalg.norm(Q,axis=1)[:,None]
        r = np.array([1.e-12,2.0,1.e8,0.5,1.4,1.,1.9999,1.,2.,.6])[:m]
        q = np.r_[Q,-Q]
        D = abs(np.r_[r,r][:,None]+2*q@directions.T)
        a = np.r_[rng.uniform(size=m),0.2]
        a = a/(2*a[:-1].sum()+a[-1])
        av = np.r_[a[:-1],a[:-1]]
        P = (np.sqrt(av).sum()+np.sqrt(a[-1]))**2
        val = (av[:,None]/D).sum(0)+a[-1]/2
        maxratio=max(maxratio, val.min()/(2*P))
        maxfrac=max(maxfrac, (val>=8*P).mean())
        maxinv=max(maxinv, (D.min(0)<=1/(4*len(q)**2)).mean())
        assert val.min() < 2*P
        assert ((val<=8*P) & (D.min(0)>1/(4*len(q)**2))).any()
print("max ratios to first-order threshold; bad fractions:", maxratio,maxfrac,maxinv)

# Q maps integer labels to Euclidean wave vectors (columns)
def calc(Q,N,delta,coeff,weight=2.,n_grid=64):
    k0=(0,0)
    labels=[p for p in product(range(-N,N+1),repeat=2) if 0<sum(map(abs,p))<=N]
    qs=np.array([Q@p for p in labels])
    qlength=np.linalg.norm(qs,axis=1)
    qhat=qs/qlength[:,None]
    D=qlength[:,None]+2*qhat@directions[::8].T
    P=(sum(np.sqrt(weight**sum(map(abs,k))*abs(c)) for k,c in coeff.items()))**2
    L=np.array([weight**sum(map(abs,k))*abs(coeff.get(k,0)) for k in labels]) @ (1/abs(D))
    good=(np.min(abs(D),axis=0)>1./(4*len(labels)**2)) & (L+abs(coeff[k0])/2<8*P)
    assert good.any()
    idx=np.argmax(good*np.min(abs(D),axis=0))
    w=directions[8*idx]
    B0={k0:w/2}
    for k,vec,d in zip(labels,qhat,D[:,idx]):
        B0[k]=vec/d
    def norm(t):
        return sum(weight**sum(map(abs,k))*np.linalg.norm(v) for k,v in t.items())
    def invert(t):
        return {k:(np.real(t.get(k,0.)) if k==k0 else t.get(k,0.))*v for k,v in B0.items()}
    def square(B):
        out={}
        for p,v in B.items():
            for q,v1 in B.items():
                k=(p[0]+q[0],p[1]+q[1])
                out[k]=out.get(k,0.)+v@v1
        return out
    def step(B):
        rhs={p:delta*v for p,v in coeff.items()}
        for p,v in square(B).items():
            rhs[p]=rhs.get(p,0.)-v
        return invert(rhs)
    B = step({})
    R=16*delta*P
    K=4*len(labels)**2
    assert norm(B)<=R/2
    assert max(map(np.linalg.norm, B0.values())) <= K
    for j in range(12):
        nxt=step(B)
        assert norm(nxt)<=R/2+K*norm(B)**2
        if j:
            assert norm({k:nxt[k]-B[k] for k in B})<=2*R*K*diff+1.e-16
        diff=norm({k:nxt[k]-B[k] for k in B})
        B=nxt
    assert norm(B)<R
    sq=square(B)
    assert norm(sq)<=norm(B)**2+1e-16
    tail=sum(abs(v) for p,v in sq.items() if sum(map(abs,p))>N)
    assert tail<=norm(B)**2/weight**(N+1)
    grid=2*pi*np.indices((n_grid,n_grid)).reshape(2,-1).T/n_grid
    def ev(k):
        return np.exp(1j*(grid@k))
    psi=np.zeros(len(grid),dtype=complex)
    for k,q in zip(labels,qs):
        psi += ev(k)*(-1j)*0 + ev(k)*(B[k]@q)/(1j*(q@q))
    v=np.zeros((len(grid),2),complex)
    div=np.zeros(len(grid),complex)
    for k,b in B.items():
        v += ev(k)[:,None]*b[None,:]
        div += 1j*((Q@k)@b)*ev(k)
    V=sum(ev(k)*c for k,c in coeff.items())
    res=(v*v).sum(1)+2*v@w-1j*div-delta*V
    F=sum(ev(k)*c for k,c in sq.items() if sum(map(abs,k))>N)
    err=np.max(abs(res-F-1j*sq[k0].imag))
    assert err < 1.e-12
    # use a shifted exponential to avoid overflow if the amplitude varies
    mu=np.exp(-2*(psi.imag-psi.imag.min()))
    mu=mu/mu.sum()
    rr=np.sqrt(abs(res)**2 @ mu)
    ff=np.sqrt(abs(F)**2 @ mu)
    assert abs(res.imag @ mu)<1.e-12 and rr<=ff+1.e-12
    assert rr <= tail+1.e-12
    assert np.max(abs(V))<=1.
    print("N=%d delta=%.3g guaranteed=%s K*4R=%.3g B/R=%.3g phase=%.3g Im(phase)=%.3g"%
        (N,delta,4*K*R<=1,4*K*R,norm(B)/R,abs(psi).max(),abs(psi.imag).max()))
    print(" residual, F, tail, predicted bound, eq. error:",*(f"{e:.4g}" for e in [rr,ff,tail,R**2/weight**(N+1),err]))

print("3. polynomial identities, contraction, residual and imaginary mean")
coeff={(0,0):0.14,(1,0):0.1+0.11j,(-1,0):0.1-0.11j,(0,1):0.2-0.1j,(0,-1):0.2+0.1j}
for Q in [np.array([[.61,-1.4],[.7,1.4]]),np.array([[1.e-10,1.2],[0.,1.6]])]:
    for N in range(1,5):
        for delta in [1.e-8,0.02]:
            calc(Q,N,delta,coeff)
