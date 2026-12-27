"""Finite checks for §9 of dilute.md. No assertions about continuum gaps."""
import numpy as np
import scipy.linalg as la
from math import pi, sqrt
rng = np.random.default_rng(20771)
ratios={}
def check(k,x,y):
    if x>y*(1+1e-9)+1e-9: raise AssertionError((k,x,y))
    if y>0: ratios[k]=max(ratios.get(k,0),x/y)

def block(T):
    return np.block([[np.zeros((T.shape[1],T.shape[1])),T.conj().T],
                     [T,np.zeros((T.shape[0],T.shape[0]))]])

# Tilt a two-dimensional finite difference Dirac operator. Test reversed
# coefficient order, boundary commutators and resolvent count sandwich.
def tilt(N):
    n=N*N
    g=np.roll(np.eye(N),-1,axis=0)-np.eye(N)
    D=np.vstack([np.kron(np.eye(N),g),np.kron(g,np.eye(N))])
    w=(1+.35*rng.random(n))**(-.5)
    for te in [0,1]:
        def T(k):
            V=D+1j*np.vstack([q*np.eye(n) for q in k])
            return np.tile(w,2)[:,None]*V if te else V*w[None,:]
        X=T([0,0])
        B=block(X)
        u=la.eigvalsh(B)
        check('factor reversal',max(abs(la.eigvalsh(X.conj().T@X)-u[-n:]**2)),1.e-10)
        for _ in range(10):
            q=(rng.random(2)-.5)*(2*pi/N)
            h=la.norm(q)
            check('cell tilt',h,5/N)
            C=block(T(q))
            check('operator tilt',la.norm(C-B,2),h)
            v=la.eigvalsh(C)
            for t in [.25,.45,.82]:
                cnt=lambda a,r:np.count_nonzero(abs(a-1)<r)
                check('count forward',cnt(u,t),cnt(v,t+h))
                check('count reverse',cnt(v,t),cnt(u,t+h))
            cut=rng.uniform(0,1,n)
            lip=max(abs(D@cut))
            chi=np.tile(cut,3)
            comm=B*chi[None,:]-chi[:,None]*B
            check('cutoff commutator',la.norm(comm,2),sqrt(2)*lip)

# For a trigonometric polynomial use the positive axial branch with zero
# transverse momentum. Restrict its frequency window to a strip and test
# the norm and the cost of discarding directions.
def strip():
    L=4100.
    b=82.
    t=.18
    a=.23
    # Values chosen for the test, not the asymptotic constants.
    m=np.arange(350,980)
    p=m*2*pi/L
    p=p[np.abs(p-1)<(1-a)*t]
    d=len(p)
    k=np.arange(-5,215)*2*pi/(8*b)
    T=.23
    k=k[np.abs(k-1)<T]
    # Fourier transform of the trapezoid with flat region |x|<=2b
    # and linear taper down to zero at 3b.
    def sinc(x): return np.sinc(x/pi)
    v=p[None,:]-k[:,None]
    C=(5*b/np.sqrt(L*8*b))*sinc(2.5*b*v)*sinc(b*v/2)
    H=la.null_space(C, rcond=1.e-12)
    assert H.shape[1]>=d-len(k)>0
    check('annihilation',la.norm(C@H,2),1.e-10)
    # One positive branch in the variable along the cutoff.
    n=4000
    x=(np.arange(n)+.5)*6*b/n-3*b
    Y=np.exp(1j*x[:,None]*p[None,:])/np.sqrt(L)*np.sqrt(6*b/n)
    chi=np.clip(3-abs(x)/b,0,1)
    der=-np.sign(x)*(abs(x)>2*b)/b
    # Midpoint quadrature across the breakpoints, independent of sinc.
    for j in [0,17,len(k)-1]:
        hats=((chi*np.exp(-1j*x*k[j])) @ Y)*np.sqrt(6*b/n)/np.sqrt(8*b)
        check('trapezoid Fourier formula',max(abs(hats-C[j])),2.e-5)
    A=Y@H
    F=((Y*(p-1)[None,:])@H)
    bound=(1-a)*t+1/b
    check('strip restriction',la.norm(chi[:,None]*F-1j*der[:,None]*A,2),bound)
    check('strip lost norm',la.norm(chi[:,None]*A,2),
          bound/T+la.norm(C@H,2)+1e-5)
    print('Strip test dimensions',d,len(k),H.shape[1])

def free():
    for L in [100.,325.,600.,1200.,2100.]:
        t=L**(-.42)
        n=int(L*(1+t)/pi)+2
        p=(pi/L)*np.arange(n)
        m=p[:,None]**2+p[None,:]**2
        inside=(m>(1-t)**2)&(m<(1+t)**2)
        out=[]
        for i in [0,1]:
            for j in [0,1]:
                out.append(int(inside[i:,j:].sum()))
        c=np.ones(n,dtype=int)*2
        c[0]=1
        assert sum(out)==int(np.dot(c,inside@c))
        ratio=np.array(out)/(L*L*t/pi)
        print('Free square',int(L),'t %.6g'%t,'ratios',np.round(ratio,6))
        check('free count versus area',max(abs(ratio-1)),15/(L*t))
        # Strict compact test space size cannot exceed a periodic count.
        z=np.arange(-n,n+1)*2*pi/L
        X=z[:,None]**2+z[None,:]**2
        s=int(((X>(1-t)**2)&(X<(1+t)**2)).sum())
        check('periodic count versus area',abs(s/(L*L*t/pi)-1),15/(L*t))
    for r in [0.25,0.05,1.e-4,1.e-8]:
        t=2.**(-240)
        b=16/(r*t)
        T=16*t/r
        check('strip loss arithmetic',(t+1/b)/T,r/8)
        check('derivative arithmetic',((1-r)*t+2/b),t*(1-r/4))
        check('boundary codimension',2**80*16*b*T,2**92/r**2)
        check('strip minimum side',16/T,8*b)
    check('retained dimension fraction',2.**(-22)+2.**(96-130),.75*2.**(-20))
    for t in [.1,.01,1e-5]:
        check('energy to frequency',max(1-sqrt(1-t/2),sqrt(1+t/2)-1),t)
        check('frequency to energy',max(abs((1+u*t)**2-1) for u in (1,-1)),3*t)
def local_variation():
    for a in [1,1.25,1.5]:
        q=np.sqrt(a)*np.pi*np.sqrt(2)
        check('renormalized cell tilt',q,8)
        check('renormalized commutator',np.sqrt(a),2)
        for w in [1.9,.01,1.e-5,2.**(-250)]:
            t=2.**(-128)*w
            L=2.**290*np.sqrt(a)/w
            b=2.**(-130)*L
            v=64*t
            check('local window separation',3*t,w/2)
            check('local strip width',16/v,8*b)
            check('local strip mass power',2.**(920+127-1200)*w,v)
            check('local square tilt',8/L,.375*t)
            check('local strip tilt',8/(8*b),v/2)
            check('local derivative',.75*t+4/b,.9*t)
            check('local loss',(t+2/b)/v,1/32)
            check('retained local rank',2.**(-22)+2.**80*16*b/L*v/t,.75*2.**(-20))
    for _ in range(200):
        N=16
        d=rng.uniform(0,.5)
        mask=rng.uniform(size=(N,N))<rng.uniform()
        p=min(np.mean(mask),1-np.mean(mask))
        z=1+d*mask
        check('local binary rms',np.mean((z/z.mean()-1)**2),d*d*p)
        check('local absolute mass',min(np.mean(abs(z-1)),np.mean(abs(z/(1+d)-1))),p*d)
        x=np.abs(z/z.mean()-1)
        for j in range(2):
            q=np.take(x,np.r_[0,1,14,15],axis=j)
            for r in [1,2]:
                check('restriction cost',np.mean(q**r),4*np.mean(x**r))
for n in [4,7,9]:tilt(n)
local_variation()
strip()
free()
for k in sorted(ratios):print('%-36s %.9g'%(k,ratios[k]))
print('PASS')

