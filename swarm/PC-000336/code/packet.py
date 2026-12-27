#!/usr/bin/env python3
"""Tests of the finite-distance comparison. Includes exact Fourier propagation
in a homogeneous medium for sampled envelopes. These are illustrative checks.
"""
import itertools as it
from math import pi, sqrt, log2, ceil
import numpy as np
from scipy.linalg import norm
from scipy.fft import fftn, ifftn

def basis(c):
    n=sqrt(c)
    I=np.eye(3)
    p=np.r_[I[2],I[1]/n]/sqrt(2)
    V=[np.zeros((6,6)) for _ in range(3)]
    for j in range(3):
        C=np.cross(I[j],I).T
        V[j][:3,3:]=-C
        V[j][3:,:3]=C/c
    return n,p,np.array(V)

def identities():
    for c in [1.,1.0001,1.76,2.]:
        n,p,V=basis(c)
        M=np.diag([1.,1.,1.,c,c,c])
        assert abs(p@M@p-1)<1.e-14
        assert norm(M@V-V.transpose(0,2,1)@M)<1e-13
        for f in (.12,1.,12.,230.):
            H=-n*f*V[0]
            assert norm(H@p/f-p)<1e-14
            assert norm(V[0]@p+p/n)<1e-14
            for j in (1,2):
                q=V[j]@p/f
                assert norm(H@q)<1e-14
                assert norm(H@q-f*q+V[j]@p)<1e-14
                assert f*f*(q@M@q)<1.00001
    x=np.linspace(-1,1,5001)
    vals=[2/np.sqrt(3)*np.cos(pi*x/2)**2,-pi/np.sqrt(3)*np.sin(pi*x),-pi*pi/np.sqrt(3)*np.cos(pi*x)]
    s=[norm(v[1:-1])**2+.5*(v[0]**2+v[-1]**2) for v in vals]
    s=np.sqrt(np.array(s)*(x[1]-x[0]))
    assert abs(s[0]-1)<1e-12 and s[1]<2 and s[2]<6
    print('symbol, cancellation and envelope norms',s)
def packet():
    # Vacuum Fourier frequencies are in cycles. The carrier is factored
    # out, and the propagated packet is recentered for the norm comparison.
    ngrid=48
    g=np.arange(ngrid)/ngrid*6-3
    u=np.where(abs(g)<1,2/np.sqrt(3)*np.cos(pi*g/2)**2,0.)
    a=fftn(u[:,None,None]*u[None,:,None]*u[None,None,:],norm='ortho')
    z=np.stack(np.meshgrid(*[np.fft.fftfreq(ngrid)*ngrid/6]*3,indexing='ij'),axis=-1)
    for c,f in [(1.,1.),(1.3,2.),(1.01,4.),(1.5,8.),(1.,16.),(2.,32.)]:
        n,p,V=basis(c)
        w=8; r=w**2
        b=z/w
        k=b+np.array([-n*f,0,0])
        K=norm(k,axis=-1)
        H=np.zeros_like(k)+p[:3]
        E=np.zeros_like(k)+p[3:]
        for j in (1,2):
            q=V[j]@p/f
            H+=b[...,j,None]*q[:3]
            E+=b[...,j,None]*q[3:]
        SH=-np.cross(k,E)
        SE=np.cross(k,H)/c
        l=f-b[...,0]/n
        err=norm(np.concatenate((SH-l[...,None]*H,n*(SE-l[...,None]*E)),axis=-1)*a[...,None])/norm(a)
        assert err*f*r<100.
        # Exponential of the Maxwell symbol using its cubic identity.
        theta=2*pi*r*K
        A=1j*n*np.sin(theta)/K
        B=c*(np.cos(theta)-1.)/K**2
        gt=H+A[...,None]*SH-B[...,None]*np.cross(k,SE)
        et=E+A[...,None]*SE+B[...,None]*np.cross(k,SH)/c
        phase=np.exp(-2j*pi*n*r*l)
        cost=norm(np.concatenate((gt*phase[...,None]-H,n*(et*phase[...,None]-E)),axis=-1)*a[...,None])/norm(a)
        assert cost<2*pi*n*r*err
        print('c f, trial residual times f r, translated packet error, evolution bound',
              c,f,*map(float,(err*r*f,cost,2*pi*n*r*err)))
def budgets():
    for logU in (10000,60000,1480000):
        dlog=26+103*logU/200
        assert 26+2*dlog<=3*logU
        assert 60+2*dlog<4*logU
        assert 1012*logU<2**64 and 64<dlog
        assert 2*dlog>=logU
        # Probabilities and reach of the unmodulated stopped test
        assert 3*(4+39)+24-3*256<=-600
        assert 100*80**3*18*9*27*4<2**logU
        assert 4*3+6*2+1<30
        # Coherent source threshold
        assert 20/2**30<1.e-7
        assert 12*1.e6*2.**(-100)+4*2.**(-40)<1.e-8
        assert 2**60/2**26>1000
        assert 60*4-3*2-233>=1
        assert 3*63<190
    # 1/r times 1/f plus flux residuals, sample Chebyshev union bound
    assert 15*20+4000+20000<1.e6
    print('packet, volume, moment and flux exponent budgets passed')
if __name__=='__main__':
    identities()
    budgets()
    packet()
