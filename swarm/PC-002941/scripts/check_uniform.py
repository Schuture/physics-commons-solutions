"""Auxiliary tests for the no-Bragg law, including a finite nonlinear gap projection.
The finite H experiment estimates the radial law from a large empirical CDF.
It does not assert elimination of all diffraction peaks to machine precision.
"""
import math
import numpy as np
from stealth import cutoff
pi=np.pi

def shells(d,beta,R):
    l=np.arange(math.ceil(R/beta))
    mult=(2*l+1)**d-np.maximum(2*l-1,0)**d
    return beta*l,mult

def gap_cdf_check(d,beta,R,n=8193):
    # Survival function of top minus second, including the deterministic zero score.
    # Integrate over winning score x+gap with second no more than x.
    dist,mult=shells(d,beta,R)
    x=np.linspace(0,R,n)
    norm=-np.expm1(-R)
    F=-np.expm1(-np.minimum(R,dist[:,None]+x[None,:]))/norm
    prod=np.exp(np.sum(np.log(F.clip(min=1.e-300))*mult[:,None],axis=0))
    u=(mult*np.exp(-dist)/norm)[:,None]*np.exp(-x)[None,:]*prod[None,:]/F.clip(min=1.e-300)
    dx=x[1]
    V=np.cumsum((u[:,1:]+u[:,:-1])*.5*dx,axis=1)
    y=sum(np.interp(R-d-x,x[1:],t,left=0.) for d,t in zip(dist,V))
    survival=y*np.exp(-x)
    # Density bound via E e^{-m} <= e (e^{-R}+1/N_ball).
    nball=(2*math.floor(1/beta)+1)**d
    C=math.e*(np.exp(-R)+1/nball)*np.sum(mult*np.exp(-dist))/norm
    slope=-np.diff(survival)/dx
    print(f'd={d} beta={beta:.4g} CDF norm={survival[0]:.9g} PDF max={max(slope):.6g} bound={C:.6g}')
    assert abs(survival[0]-1)<.001 and max(slope)<C+.002 and min(slope)>-.001
    return x,1-survival

def phase_field(n,beta,R,M,seed,cdf=None):
    rng=np.random.default_rng(seed)
    H=-np.log(rng.uniform(np.exp(-R),1,n))
    z=rng.uniform(-pi,pi,n)
    # Exact top two for the triangular kernels in one dimension using directional sweeps.
    B=math.ceil(R/beta)+1
    assert n>2*B
    def left(y):
        a=np.zeros(n);b=a.copy();winner=np.zeros(n,int)
        t=s=0.;j=0
        for i in range(-B,n):
            t=max(t-beta,0.);s=max(s-beta,0.)
            if y[i]>=t:
                t,s,j=y[i],t,i
            elif y[i]>s:
                s=y[i]
            if i>=0:
                a[i],b[i],winner[i]=t,s,j
        return a,b,winner
    a,b,j=left(H)
    r,s,k=left(H[::-1])
    r=np.roll(r[::-1],-1)-beta;s=np.roll(s[::-1],-1)-beta
    k=n-1-np.roll(k[::-1],-1);k[-1]+=n
    t=np.maximum(a,r)-np.where(a>=r,np.maximum(b,r),np.maximum(a,s))
    winner=np.where(a>=r,j,k)
    if cdf is None:
        F=np.empty(n)
        F[np.argsort(t)]=(np.arange(n)+.5)/n
    else:
        F=np.interp(t,*cdf)
    R0=np.sqrt(np.maximum(0.,F*(2-F)))
    g=R0*np.cos(z[winner%n]+(np.arange(n)-winner)*(2*pi/M))/2
    print(f'   tent sample n={n} beta={beta} shift max={np.max(abs(g)):.6g} nearest jump={np.max(abs(g-np.roll(g,1))):.6g}',
          f'opposite defect={np.max(abs(g+np.roll(g,M//2))):.6g}')
    print('   reciprocal Fourier means of X',*[float(abs(np.mean(np.exp(2j*pi*k*g)))) for k in [1,2,3]])
    assert np.max(abs(t-np.roll(t,1)))<2.001*beta
    return g

def correct(X,A,K,h=lambda x:0.,order=6):
    n=len(X)
    t=2*pi*np.fft.rfftfreq(n)
    cut=cutoff(t,K)
    c=np.zeros(n)
    for it in range(24):
        l=X+c-A;u=X+c+A
        L=l+h(l);U=u+h(u)
        T=np.fft.rfft((h(l)+h(u))/2+X)
        q=1.
        for m in range(2,order+1):
            q=q*(-1j*t)
            T+=q*np.fft.rfft(.5*(L**m+U**m))/math.factorial(m)
        r=-np.fft.irfft(cut*T,n)
        if max(abs(c-r))<5.e-15:return c,L,U,it
        c=r
    raise RuntimeError('convergence failed')

def spectral_check():
    rng=np.random.default_rng(3785)
    n=32768
    M=20
    X=phase_field(n,.002,8,M,113)
    X+=.003*rng.uniform(-1,1,n)
    A=rng.uniform(.009,.018,n)
    # A small smooth final warp is fixed a priori for the gap check only.
    # Its derivative is positive after adding identity, and h is odd.
    def h(l):return .001*np.sin(2*pi*l)
    for K in [.011,.003,.0015]:
        c,L,U,it=correct(X,A,K,h)
        minsep=np.min(1+np.roll(L,-1)-U)
        idx=np.arange(1,math.ceil(n*K/2/pi))
        modes=np.array([.5*np.mean(np.exp(-1j*j*2*pi/n*(np.arange(n)+d))) for d in (L,U) for j in idx]).reshape(2,-1).sum(axis=0)
        print(f'   K={K} max correction={max(abs(c)):.6g} min inter-pair gap={minsep:.6g} min intra={min(U-L):.6g} its={it} zeros={len(idx)} max amplitude={max(abs(modes)):.5g}')
        assert minsep>.1 and min(U-L)>.012 and max(abs(modes))<1.e-12
        # Own jitter derivative and aggregate common center response to all half-separations.
        r=1.e-5
        xx=X.copy();xx[17]+=r
        dc=(correct(xx,A,K,h)[0]-c)/r
        cp,Lp,Up,_=correct(X,A+r,K,h)
        dC=((Up+Lp)-(U+L))/(2*r)
        dA=((Up-Lp)-(U-L))/(2*r)
        D=lambda u,l:1/3-(u-l)+(u-l)**2+(u+l)**2
        dg=(D(Up,Lp)-D(U,L))/(2*r)
        print(f'       own= {dc[17]:.6g}, max/K={max(abs(dc))/K:.6g}, max speed of centers={max(abs(dC)):.6g}, half separation err={max(abs(dA-1)):.6g}, |dg+1|={max(abs(dg+1)):.6g}')
        assert max(abs(dc))<2*K and max(abs(dC))<.01 and max(abs(dA-1))<.01 and max(abs(dg+1))<.2

def warp_check(d,N=24):
    # Periodic solver for det(I+Dh)=f, with a smooth artificial probability density
    # and a small smooth density feedback. Check nonlinear divergence and mass.
    x=np.array(np.meshgrid(*([np.arange(N)/N]*d),indexing='ij'))
    t=np.array(np.meshgrid(*([2*pi*N*np.fft.fftfreq(N)]*d),indexing='ij'))
    den=np.sum(t*t,axis=0)
    den.flat[0]=1.
    h=0*x
    DH=np.zeros(x.shape+(d,))
    shape=(N,)*d
    def step(h,DH):
        f=1+.024*np.prod(np.cos(2*pi*x),axis=0)+.04*np.sum(h,axis=0)
        D=np.moveaxis(DH,0,-2)
        y=np.linalg.det(D+np.eye(d))
        rhs=f-y+np.trace(D,axis1=-2,axis2=-1)
        H=-1j*t*np.fft.fftn(rhs)/den
        z=np.stack([np.fft.ifftn(g).real for g in H])
        B=np.stack([np.stack([np.fft.ifftn(1j*v*g).real for v in t],axis=-1) for g in H])
        return z,B,max(abs((y-f).ravel())),float(abs(y.mean()-1.)),np.linalg.eigvalsh(np.eye(d)+D).min()
    for i in range(18):
        h,DH,res,mass,minimum=step(h,DH)
    print(f'torus d={d} fixed density check: det error={res:.6g} mass error={mass:.6g} min derivative={minimum:.6g}')
    assert mass<1.e-12 and minimum>.95 and res<1.e-10
    # Grid pushforward for an exactly solved density to a few modes.
    for k in [np.ones(d),np.eye(d)[0]]:
        mode=np.exp(2j*pi*np.tensordot(k,x+h,axes=(0,0)))
        assert abs(np.mean((1+.024*np.prod(np.cos(2*pi*x),axis=0)+.04*np.sum(h,axis=0))*mode))<1.e-10

def kernels():
    n=65536
    t=2*pi*np.fft.fftfreq(n)
    for K in [.04,.02,.01,.005]:
        chi=cutoff(t,K)
        for j in (0,1,2):
            k=np.fft.ifft(chi*(-1j*t/K)**j)
            l1=sum(abs(k));linf=max(abs(k))
            print(f'kernel K={K} j={j} l1={l1:.6g}, linf/K={linf/K:.6g}')
            assert l1<20 and linf<3*K
if __name__=='__main__':
    for d in (1,2,3):
        for beta in (.12,.05):
            cdf=gap_cdf_check(d,beta,12)
        if d==1:phase_field(8192,.05,12,16,127,cdf)
        warp_check(d)
    kernels()
    spectral_check()
    print('All uniform-law checks passed.')
