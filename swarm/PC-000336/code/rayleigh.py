#!/usr/bin/env python3
"""Finite algebra and inequality checks for rayleigh.md.
Uses full enumeration, including the resampled matrices, on 3^3 sites.
The nine independent bits color the coordinate layers with additive contributions.
No numerical substitute for the infinite-space or large-scale estimates.
"""
from math import pi,sqrt,ceil,log,exp
from itertools import product
import numpy as np
from scipy.linalg import norm, block_diag, eigvalsh
from scipy.fft import fftn
from scipy.integrate import quad
from scipy.special import erf
rng=np.random.default_rng(76361)
def sym(a):
    return (a+a.conj().swapaxes(-1,-2))/2
def transpose(a):
    return a.conj().T
def spectral(a):
    return np.max(np.abs(eigvalsh(sym(a))))
def tensor(k):
    return k[...,None,:]*k[...,:,None]
def projection(k):
    k2=np.einsum('...i,...i->...',k,k)
    return tensor(k)/np.where(k2==0,1.,k2)[...,None,None]
def test_small():
    n=3
    d=n**3
    ninput=3*n
    m=3*d
    f=.8
    contrast=1.
    t=.035
    K=np.stack(np.meshgrid(*[np.fft.fftfreq(n)*n]*3,indexing='ij'),axis=-1).reshape(d,3)
    kval=norm(K,axis=-1)
    I=np.eye(3)
    In=np.eye(m)
    # The final bound uses a much wider cutoff to control large contrasts.
    high=np.clip((kval/f-1.5)/.4,0,1)
    low=np.repeat(1-high,3)
    pp=projection(K)
    G=block_diag(*[h*((I-P)/(r*r/f**2-1)-P) for h,P,r in zip(high,pp,kval)])
    Z=block_diag(*[(I-P)*(r/f)**2-I for P,r in zip(pp,kval)])
    C=block_diag(*[1j*np.cross(k,I).T for k in K])
    A=np.kron(np.exp(-2j*pi*K@K.T/n)/sqrt(d),I)
    assert norm(A.conj().T@A-In)<1.e-14
    assert norm(Z@G-np.diag(1-low))<2.e-14
    assert norm(C@C/f**2-Z-In)<2.e-14
    assert eigvalsh(G)[-1]*contrast<.5
    gp=transpose(A)@G@A
    B=[];U=[];Ks=[]
    layers=(K.astype(int)%n)+n*np.arange(3)[None,:]
    support=[np.repeat(np.any(layers==j,axis=1),3) for j in range(ninput)]
    for state in range(2**ninput):
        b=np.repeat(np.sum((state>>layers)%2,axis=1),3)*contrast/3
        u=np.linalg.inv(In-gp*b)
        k=b[:,None]*u
        assert norm(k-transpose(k))<1.e-12
        assert eigvalsh(k)[0]>-1.e-12 and eigvalsh(k)[-1]<2*contrast
        assert spectral(gp)<=1+1.e-12
        B.append(b);U.append(u);Ks.append(k)
    Kf=np.array([A@s@transpose(A) for s in Ks])
    M=Kf.mean(axis=0)
    blocks=np.array([M[3*i:3*(i+1),3*i:3*(i+1)] for i in range(d)])
    assert norm(M-block_diag(*blocks))<1.e-12
    assert norm(blocks[0]-np.trace(blocks[0])*I/3)<1.e-12
    diag=Z-low[:,None]*M
    dist=np.repeat([np.min(abs(eigvalsh(diag[3*j:3*(j+1),3*j:3*(j+1)]))) for j in range(d)],3)
    low_mask=low>0
    weight=low_mask/(t+dist)
    s=np.sqrt(weight)
    X=s[:,None]*(Kf-M)*s
    proxy=[]
    max_variance_ratio=max_shift=0
    for state in range(2**ninput):
        v=np.zeros_like(G,dtype=complex)
        for j in range(ninput):
            alt=state^(2**j)
            delta=B[state]-B[alt]
            assert norm(Ks[state]-Ks[alt]-transpose(U[alt])@(delta[:,None]*U[state]))<2.e-14
            assert norm(U[alt]-U[state]+U[alt]@gp@(delta[:,None]*U[state]))<2.e-14
            e=X[state]-X[alt]
            v+=.25*(e@e)
        proxy.append(v)
        q=U[state]@transpose(A)*s
        max_local=max([norm(q[a])**2 for a in support])
        T=max([np.linalg.norm(um,ord=2) for um in U]) if state==0 else T
        bound=.5*3*contrast**2*(1+T*contrast)**2*max_local*T**2/t
        assert spectral(v)<=bound
        max_variance_ratio=max(max_variance_ratio,spectral(v)/bound)
        k=Kf[state]
        for a in range(d if state==0 else 0):
            sh=np.mod(K+K[a],n).astype(int)@np.array([n*n,n,1])
            bdiff=norm(blocks[a]-blocks[0],ord=2)
            gdiff=np.max([spectral(G[3*q:3*q+3,3*q:3*q+3]-G[3*p:3*p+3,3*p:3*p+3]) for p,q in enumerate(sh)])
            assert bdiff<=4*contrast**2*gdiff+2.e-14
            if gdiff>1.e-12:max_shift=max(max_shift,bdiff/(4*contrast**2*gdiff))
        # Full Maxwell pencil to projected low equation, with arbitrary residual.
        ef=rng.normal(size=m)+1j*rng.normal(size=m)
        hf=rng.normal(size=m)+1j*rng.normal(size=m)
        qh=1j*C@ef-f*hf
        qe=-1j*C@hf-f*(A@((1+B[state])*(transpose(A)@ef)))
        r=qe/f-1j*C@qh/f**2
        u=low*ef
        assert norm(ef-A@U[state]@transpose(A)@(u+G@r))<1.e-13*norm(ef)
        assert norm(diag@u-low*((k-M)@u+k@G@r+r))<3.e-14*norm(ef)
        # scalar weights, allow mode splitting or avoided crossings
        lhs=norm(np.sqrt(t+dist)*u)
        rhs=norm(s*(diag@u))+sqrt(2*t)*norm(u)
        assert lhs<=rhs+1.e-12
    evX=np.linalg.eigvalsh(X)
    evV=np.linalg.eigvalsh(np.array(proxy))
    print('full enumeration, states, dim, max variance ratio, max shift ratio',
          len(Ks),m,max_variance_ratio,max_shift)
    for p in (1,2,4,8,24):
        a=(np.sum(evX**(2*p))/len(X))**(1/(2*p))
        b=sqrt(2*(2*p-1))*(np.sum(evV**p)/len(X))**(1/(2*p))
        assert a<=b
        print('Schatten moment, value, Efron-Stein upper',p,a,b)
def lines():
    # An anisotropic, cubic-symmetric synthetic mean symbol, noncommuting with P.
    worst=0
    for Lf in [14.,91.,512.]:
        t=1./Lf
        count=0
        for j in range(40):
            y,z=rng.random(2)*1.7
            x=np.arange(ceil(max(y,z)*Lf),ceil(6*Lf))/Lf
            k=np.column_stack([x,y*np.ones_like(x),z*np.ones_like(x)])
            P=projection(k)
            a=(k**2).sum(-1)
            T=np.eye(3)-P
            B=1.7*np.eye(3)+.01*k[...,None,:]**2*np.eye(3)/7+.01*tensor(np.sin(k))
            m=a[:,None,None]*T-np.eye(3)-B
            e=np.linalg.eigvalsh(m)
            dist=np.min(abs(e),axis=-1)
            assert (e[:,0]<=-.99999).all()
            for q in [1,2]:
                mask=x>=1/(2*sqrt(3))
                assert np.min(np.diff(e[mask,q]))*Lf>.44
            ds=np.sum(1./(t+dist))/(Lf*(1+abs(log(t))))
            for h in np.geomspace(t,.5,5):
                n=np.count_nonzero(dist<h)
                assert n<=14*Lf*h
                count=max(count,n)
            worst=max(worst,ds)
            assert ds<=12.
            # Fourier slice test by inverse discrete Fourier transform
            b=rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
            p=np.arange(-4,5)
            u=np.exp(2j*pi*x[None,:]*p[:,None]/32.)@(b/np.sqrt(t+dist))/sqrt(Lf)
            assert norm(u)<=sqrt(len(p)*ds*(1+abs(log(t))))*norm(b)
        print('Lf, max line count, worst weighted slice ratio',Lf,count,worst)
def scales():
    for logN in (256.,411.,628.,900.):
        m=1+logN
        assert -m**3+31*logN+180*m*logN<0
        # radius cutoff m, tile radius m^5, # per color m^12.
        assert m**(12-6)>m**3
        assert log(2)*44*m>30*logN
    for fr in np.geomspace(1.e-10,1.,40):
        k=np.exp2(np.arange(-80.,80.))
        assert np.sum(np.minimum(1.,k[k>=1]*fr)*k[k>=1]**(-.5))<8*sqrt(fr)
        # local energy descent on dyadic balls (forcing varies with sqrt(r))
        assert np.sum(np.sqrt(k[k<=1]))<4
    # Adjacent unit cube local norm to torus estimate using near-resolvent weights
    x=rng.normal(size=31)*13
    for s in (1,2,4):
        for r in [.7,1.3,20.]:
            y=rng.normal(size=31)*3.
            d=abs(y-x)/r
            a=(1+abs(x)/r)**(-s); b=(1+abs(y)/r)**(-s)
            assert np.all(abs(a/b-1)<=s*d*(1+d)**s+1.e-12)
    print('dyadic, weight and averaging budgets passed')
def time_band():
    # Direct Plancherel check for sinc multiplier. Bandlimited window phi=1[-b,b].
    for h in (3.,14.,170.):
        n=256
        lam=np.sort(rng.random(n)*4)
        y=rng.normal(size=(3,n))+1j*rng.normal(size=(3,n))
        t=np.linspace(-h,h,1025)
        uv=y@np.exp(2j*pi*lam[:,None]*t)
        z=np.sum(abs(uv)**2,axis=0)
        avg=(z[0]+z[-1]+2*z[1:-1].sum())/1024
        # intersection length of scaled frequency intervals
        w=np.maximum(0.,.25-h*abs(lam[None,:]-lam[:,None]))
        upper=(np.sum(transpose(y)@y*w).real)/(.25*np.sinc(.25))**2
        print('time, scaled local time integral, Fourier upper',h,avg,upper)
        assert avg<upper
if __name__=='__main__':
    test_small()
    scales()
    lines()
    time_band()
