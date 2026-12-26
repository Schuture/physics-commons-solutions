"""Sanity checks for the phase derivative formula, envelopes, local Fourier
estimates and concentration argument. These are numerical tests only.
"""
from math import log,pi,sqrt
import numpy as np
from flat_search import Orbit
from period_tuning import Spectrum,grid
from scipy.special import ndtr
from itertools import product
rng=np.random.default_rng(71081)

def reference(n):
    a,b=grid(n)
    a,b=a+rng.uniform(-.005,.005,n)/n,b+rng.uniform(-.005,.005,n)/n
    s=Spectrum(a,b)
    # Interpolation for the mean of the reference distribution
    Hv=np.zeros_like(s.H)
    w=np.zeros(n)
    for u in s.nodes:
        t=s.m+u*s.g/2
        G=s.base(t)*np.sqrt(t)
        w+=(t-s.m)*G
        Hv+=s.ratio(t,s.m)*G
    z=np.linalg.solve(Hv.T,w)
    assert abs(sum(z))<1.e-12
    print('reference n',n,'residual mean',abs(sum(z)))
    # Conditional density ratio on arbitrary consecutive index sets
    i=np.arange(n)
    d=np.abs(i[:,None]-i)+np.eye(n)
    M=(1-np.eye(n))*(-.5*np.log(1-(.76/d)**2))
    osc=0.
    for l in range(n):
        for r in range(l+1,n+1):
            edge=.5*sum(np.log(b[l:r]/a[l:r]))
            cross=M[l:r,:l].sum()+M[l:r,r:].sum()
            osc=max(osc,cross+edge)
    assert osc<6*(1+log(n))
    print('max log ratio estimate',osc,'coarse bound',6*(1+log(n)))
    ic=np.arange(1.,n+1)
    W=abs(s.H)*np.sqrt(s.m[:,None])
    assert np.max(W*d*np.sqrt(ic[None,:]/ic[:,None]))<25
    print('H weighted entry constant',np.max(W*d*np.sqrt(ic[None,:]/ic[:,None])),
          'op norm',np.linalg.norm(W,2))
    assert np.linalg.norm(W,2)<500*(1+log(n))
    # Products and summation by parts for distant factors
    x=s.m+np.cos(rng.uniform(0,pi,(100,n)))*s.g/2
    y=n*(x-s.m)
    pre=np.c_[np.zeros(len(y)),np.cumsum(y,axis=1)]
    for i in range(n):
        R=(x-s.m)/(s.m[i]-s.m+s.I[i])
        R[:,i]=0
        # check even for immediate neighbors
        assert np.max(abs(R))<.4
        assert np.max(abs(np.log(1-R)+R)*(np.arange(n)-i)**2)<2
        for cutoff in [1,2,5,12]:
            left=np.arange(i-cutoff,-1,-1)
            right=np.arange(i+cutoff,n)
            for v in (left,right):
                if not len(v):continue
                S=np.max(abs(np.cumsum(y[:,v],axis=1))/np.sqrt(np.arange(len(v))+1),axis=1)
                assert np.max(abs(R[:,v].sum(axis=1))-10*S/sqrt(cutoff))<1.e-12
    # conditional signs for the logarithmic ground derivative
    if n<=8:
        signs=np.array(list(product([-1.,1.],repeat=n)))
        p=rng.uniform(0,pi,n)
        t=s.m+s.g*np.cos(p)/2
        c=-s.g*np.sin(p)*s.phi_speed(p)/(4*t)
        for j in range(5):
            z=1+j
            assert np.log(np.exp(z*(signs@c)).mean())<=z*z*(c@c)/2+1.e-12

def traj(n,N=4096,period=None):
    a,b=grid(n)
    if period is None:
        s=Spectrum(a+rng.uniform(-.005,.005,n)/n,b+rng.uniform(-.005,.005,n)/n)
        period=8*n
    else:
        from period_tuning import integrate
        s,turns,err=integrate(a,b,period,steps=3)
        for r in range(4):
            adjust=s.right(2*pi*turns/period-s.omega)
            s=Spectrum(s.a+adjust[:n],s.b+adjust[n:])
        assert np.max(abs(period*s.omega-turns*2*pi))<1.e-10
    orb=Orbit(s,32)
    alpha=rng.uniform(0,2*pi,n)
    t=np.arange(N)*(period/N)
    q,D,p=orb.batched(alpha+(t[:,None]*s.omega)%(2*pi),tol=1.e-12)
    x=s.m+.5*s.g*np.cos(p)
    dx=-.5*s.g*np.sin(p)*np.array([s.phi_speed(row) for row in p])
    B=.5*np.sum(dx/x,axis=1)
    F=n*(s.m-x)
    DF=-n*dx
    for i in range(n):
        js=np.arange(n)!=i
        prod=np.prod((s.m[i]-x[:,js])/(s.m[i]-s.m[js]),axis=1)
        logd=np.sum(-dx[:,js]/(s.m[i]-x[:,js]),axis=1)
        F[:,i]*=prod
        DF[:,i]=DF[:,i]*prod+F[:,i]*logd
    return s,t,q,D,p,B,F,DF

def diff(v,h):
    return (np.roll(v,2,axis=0)-8*np.roll(v,1,axis=0)+8*np.roll(v,-1,axis=0)-
            np.roll(v,-2,axis=0))/(12*h)

def frame(n):
    N=8192
    s,t,q,D,p,B,F,DF=traj(n,N)
    dx=t[1]
    k=np.sqrt(s.m)
    err=np.amax(abs(D-DF@s.H/n))
    assert err<1.e-10
    print('trajectory n',n,'gradient err',err,'product sup',abs(F).max())
    G=(DF-2*F*B[:,None])/(2*k)
    J=diff(G,dx)/k+F
    U=F+J
    Z=(F-J+2j*G)*np.exp(2j*t[:,None]*k)
    def ie(v):return np.amax(abs(v[6:-6]))
    err1=ie(diff(B,dx)-q+B**2)
    err2=ie(diff(F,dx)-DF)
    err3=ie(diff(J,dx)+2*B[:,None]*J+2*k*G)
    err4=ie(diff(Z,dx)-2*B[:,None]*np.exp(2j*t[:,None]*k)*U)
    err5=ie(diff(U,dx)-2*B[:,None]*np.real(np.exp(-2j*t[:,None]*k)*Z))
    print('ODE residuals',' '.join('%.4g'%v for v in (err1,err2,err3,err4,err5)))
    assert max(err1,err2,err3,err4,err5)<.001
    R=100*(max(abs(B))+k)
    assert ie(G*k/R)+ie(J*(k/R)**2)<10*ie(F)
    sel=np.r_[k,np.geomspace(.04,2.,16)]
    H=(np.arange(N)+1)*dx
    P=H[-1]
    A=1.
    # Intervals with origin 0 and several starting points. We test up to
    # n*k (the proof uses n*k divided by a large power of log n).
    for offset in [0,N//5,N//3]:
        Q=np.roll(q,offset)
        Zq=np.cumsum(Q[:,None]*np.exp(2j*t[:,None]*sel),axis=0)*dx
        use=(H[:,None]>=1/sel)&(H[:,None]<=n*sel)
        A=max(A,np.max(abs(Zq)*np.sqrt(n/(H[:,None]*sel))*use))
    print('sampled normalized Fourier sup',A)
    Bint=np.cumsum(B[:,None]*np.exp(2j*t[:,None]*sel),axis=0)*dx
    br=float(np.max(abs(Bint)*np.sqrt(n*sel/H[:,None])*(H[:,None]<=n*sel)))
    zp=float(np.max(abs(Z[7:-6]-Z[6])*np.sqrt(n*k/H[:N-13,None])*(H[:N-13,None]<=n*k)))
    print('B and Z half-power seminorm samples',br,zp)
    assert br<100*A and zp<1000*A
    L=1+log(n)
    gr=0.
    for v in sel:
        f=np.cumsum(D*np.exp(2j*t*v)[:,None],axis=0)*dx
        use=(H>=1/v)&(H<=n*v)
        gr=max(gr,np.max(np.linalg.norm(f,axis=1)*np.sqrt(n/(v*H))*use/(1+A*np.sqrt(H/(n*v)))))
        close=(k>=v/2)&(k<=2*v)
        if sum(close)>1:
            assert np.min(np.diff(k[close]))>=.1/(n*v)
        for h in H[use][::64]:
            u=np.minimum(h,1./np.maximum(1.e-12,abs(k[close]-v)))
            assert sum(u*u)<100*n*v*h and sum(u)<100*n*v*L
    norm=np.linalg.norm(D,2)*sqrt(dx*n)
    print('normalized test gradient',gr,'and global operator norm',norm)
    assert gr<100*L**3 and norm<100*L**3
    # Gram estimate for separated frequencies and dyadic step differences
    start=8
    for u in 2.**np.arange(-4,1):
        band=(k>=u)&(k<2*u)
        if not np.any(band): continue
        n0=int(n*u/dx)
        E=np.exp(-2j*t[start:start+n0,None]*k[band])
        bound=100*n*u*L
        assert np.linalg.norm(E,2)**2*dx<bound
        S=Z[start:start+n0][:,band]
        old=np.tile(S[0],(len(S),1))
        for j in range(1,6):
            ir=np.arange(len(S))*2**j//len(S)
            ix=np.searchsorted(ir,ir)
            step=S[ix]
            assert np.linalg.norm(E*(step-old),2)**2*dx<=2**j*bound*np.max(abs(step-old))**2+1.e-12
            old=step

def gaussian():
    m=160000
    X=rng.normal(size=(m,4))
    Y=rng.normal(size=(m,4))
    u=.7
    W=X*np.cos(u)+Y*np.sin(u)
    T=Y*np.cos(u)-X*np.sin(u)
    assert np.amax(abs(W.T@T/m))<.01
    F=lambda a:np.sin(2*pi*ndtr(a)).sum(axis=1)
    D=np.cos(2*pi*ndtr(W))
    N=(D*T).sum(axis=1)
    for p in [2,4,8,12]:
        norm=lambda x:(np.mean(abs(x)**p))**(1/p)
        letter=norm(F(X)-F(Y))/(np.sqrt(p)*norm(np.linalg.norm(D,axis=1)))
        assert letter<10
        print('Gaussian rotation p',p,'ratio',letter,'tangent',norm(N))
if __name__=='__main__':
    for n in (2,5,8,32,80):reference(n)
    for n in (3,7,15):frame(n)
    gaussian()
