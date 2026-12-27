#!/usr/bin/env python3
"""Small checks for threshold.md. Double precision only, no theorem depends on
these calculations. Frequencies are cycles, and energy half-space is positive.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn, roots_legendre, expit
from scipy.linalg import eigh, norm
from math import pi
from itertools import product

def gauss(a,b,n):
    x,w=roots_legendre(n)
    return (a+b)/2+(b-a)/2*x,w*((b-a)/2)

def chi(s):
    x=np.maximum(1.e-16,np.minimum(1-1.e-16,2*np.abs(s)-1))
    return expit(1/x-1/(1-x))

def profile(k):
    # smooth real radial unit integral supported within radius 1/4
    r,w=gauss(0.,1.,96)
    w*=r*r*np.exp(-1./(1-r*r))
    w/=w.sum()
    return np.sinc(k[...,None]*(.5*r))@w

def symbol(z,n,f,r):
    # 1/2 times angular integral of P_T with axis r.
    # Scaled frequency z and scaled distance r. Divide out f^3.
    q=n*z
    u=2*pi*r*q
    a=spherical_jn(0,u)
    b=spherical_jn(2,u)
    j=np.stack([2*a-b,2*a+2*b],axis=-1)
    return j*(2*pi/3*n*q**2*profile(q*f)**2)[:,None]

def vacuum():
    print('vacuum and homogeneous dielectric. D(T/f) positive magnetic kernel')
    print('r, index, f, transverse and parallel scaled by 8*pi*(r/f)^3')
    worst=0
    for r,n,f in product((24.,32.,40.),(1.,2.),(.015,.2)):
        z,w=gauss(0.,1.,900)
        a=1/(512*r)
        high=(w*chi(z))@symbol(z,n,f,r)
        low=a*(w*chi(z))@symbol(a*z,n,f,r)
        scaled=(high-low)*(8*pi*r**3)
        print(r,n,f,*scaled)
        err=np.max(abs(scaled-[-1,2]))
        worst=max(worst,err)
        assert err<1.e-2
        assert max(abs(low))<(4*pi/9)*(a*n)**3+1.e-18
        # local norm^2 O(f^(3+2q)) of the positive-frequency projection
        for q in (0,1):
            v=(w*z**(2*q))@symbol(z,n,f,0)
            assert np.all(v<=(4*pi*n**3/3)/(3+2*q)+1.e-10)
            assert min(v)>.6*(4*pi*n**3/3)/(3+2*q)
    print('max scaled kernel error',worst)
    # Radial dipole exterior field. Angular averages of the translated kernel
    # at radius s, both entries tested independently against the central value.
    c,w=gauss(-1.,1.,50)
    for r in (.6,1.,15.):
        for s in (.02,.19,.25):
            d=r*r+s*s+2*r*s*c
            p=(r+s*c)**2/d
            y=np.stack([3*(1-p)/2-1,3*p-1],axis=-1)*d[:,None]**(-1.5)
            assert max(abs(r**3*(w@y)/2-[-1,2]))<1.e-11

def temporal():
    # Positive-band Fourier identity and Cauchy estimates in dimensionless time.
    r=3.1;f=.2;n=1.1
    d=.023
    e=2
    # Equal mesh, half step offset.
    N=2**15
    z=(np.arange(N)-N//2+.5)*4/N
    dt=.25
    t=np.fft.fftfreq(N,4/N)
    zabs=abs(z)
    base=(chi(z)-chi(z/d))/z**e
    a=((z>d/2)&(z<1.))*(z**e)*symbol(zabs,n,f,r)[:,0]
    # opposite signs in the two Fourier sums cancel the half-step phase
    F=np.fft.fft(base)*(4/N)
    A=np.fft.ifft(a)*4
    J=(4/N)*(base@a)
    assert abs(J-(F@A)*dt)<2.e-13
    assert abs(J)>1.e-4
    near=abs(t)<.125
    mid=(abs(t)>=.125)&(abs(t)<=300)
    far=abs(t)>300
    assert abs(F[far]@A[far])*dt<.01*abs(J)
    # The proof uses a much smaller lower time where needed.
    assert abs(F[mid]@A[mid])<=norm(F[mid])*norm(A[mid])
    print('temporal convolution, resolved pair, near time, middle, tail',
          J,*[abs(F[j]@A[j])*dt for j in (near,mid,far)])
    # Two decay powers on each of the high-frequency blocks vs. shell count.
    for m in (0,1,2):
        r0=3+m
        v=sum(2.**(k*r0)*(1+2.**k)**(-8) for k in range(128))
        assert v<1./(1-2.**(r0-8))
        assert sum(2.**(-k*r0) for k in range(128))<1.2
    # finite distance, time and energy tail cost
    rng=np.random.default_rng(404)
    for p in [3,5,10,60]:
        for _ in range(50):
            b=1.+rng.random()*100
            R=8*p*b
            r=R*rng.random(200)+R
            assert np.all((r-b)**p>=.75*r**p)

def algebra():
    """Pure point finite system on a 3^3 Fourier collocation mesh.
    Check the second order forcing, the null space and the energy identity.
    """
    x=np.array(list(product(range(-1,2),repeat=3)))
    n=len(x);F=np.exp(2j*pi*x@x.T/3)/np.sqrt(n)
    c=np.zeros((n,3,n,3),complex)
    for i,k in enumerate(x):
        # i k cross
        c[i,:,i,:]=1j*np.cross(k,np.eye(3)).T
    c=c.reshape(3*n,3*n)
    G=np.kron(F,np.eye(3))
    C=G@c@G.conj().T
    g=np.linalg.pinv(C)
    pl=np.eye(3*n)-C@g
    assert norm(pl@pl-pl)<1.e-12
    rng=np.random.default_rng(7)
    for contrast in (1.,2.,7.):
        w=np.repeat(1+(contrast-1)*rng.random(n),3)
        # Ordinary self-adjoint representation
        B=1j*C/np.sqrt(w)
        O=np.zeros_like(C)
        t=np.block([[O,B],[B.conj().T,O]])
        v,V=eigh(t)
        low=abs(v)<1.e-8
        H=V[:3*n,:]
        assert norm(H[:,low]@H[:,low].conj().T-pl)<1.e-11
        assert norm(H[:,v>1.e-8]@H[:,v>1.e-8].conj().T-(np.eye(3*n)-pl)/2)<1.e-11
        assert norm(C@((C@H)/w[:,None])-H*v**2)<1.e-11
        a=.2;freq=1.7
        s=v/freq
        D=(chi(s)-chi(s/a))*(v>0)
        x0=np.zeros(2*3*n);x0[0]=1.
        y=np.zeros_like(x0);y[9]=1.
        u=V.conj().T@x0;z=y@V
        for j in (0,1):
            for k in (0,1):
                m=np.where(low,1.,s)**(-j-k)
                b=np.linalg.matrix_power(t,k)@x0
                h=np.linalg.matrix_power(t,j)@y
                p=h.conj()@V@((D*m)*(V.conj().T@b))
                assert abs(p-freq**(j+k)*z@(D*u))<1.e-13
        print('contrast, static dimension, magnetic basis projector residual',
              contrast,low.sum(),norm(H[:,low]@H[:,low].conj().T-pl))
if __name__=='__main__':
    algebra()
    vacuum()
    temporal()
    print('all checks passed')
