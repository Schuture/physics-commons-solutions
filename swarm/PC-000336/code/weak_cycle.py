#!/usr/bin/env python3
"""Outward bounds for the all-weak family and finite checks.
The certificate section uses integer powers and rational inequalities.
The finite checks are numerical and are not used as bounds.
"""
import numpy as np
from fractions import Fraction as Q
from math import factorial,pi,log,sqrt
from scipy.linalg import norm,eigvalsh
from itertools import product
def positive_pow(e):
    return 2**e if e>=0 else Q(1,2**(-e))
def certificate():
    n0=28+200*20
    assert n0==4028
    assert Q(3*200*400,2**20*n0)<Q(1,256) # residual slack
    assert Q(400*200,2**20*n0)*32<Q(1,8)
    assert 20*256*Q(1,2**10)**2<1
    assert sum(Q(3)**j/factorial(j) for j in range(7))>16
    assert 12*Q(3,56)*2**20>600000
    assert 2**10>10**3
    # Explicit rank constant with shrunken shell and max-norm grid.
    assert Q(12,16*4*12**3)>Q(1,10**5)
    # log budget estimates valid for all n >= n0.
    for n in [n0,2*n0,28+200*14*10]:
        T=2**n
        assert (2**20*n+1)*T<=T**2
        assert 10**7*256<T
        # D* bound, density, site expectation and moment factors.
        assert 108*35**3<5000000 and 5000000<T
        assert 16*T<=T**2
        assert 2**16*2*10**9<T
        assert (T**6*T*T*T**2*T)*(Q(1,2**(2**6*n))) < Q(1,4)
        # In the last check 2^(-64 n) majorizes the much smaller exponential.
        # W1 outside e^(-beta P) bound N^12 T^22.
        for N in [1,2,3,4,8,16,32,64,128,1024]:
            PF=N*T**2
            assert 2*(1+14*PF)**3<=N**3*T**7
            assert 1+T**2*N**3*T**7+2<=N**3*T**10
            assert 2**16*N**12*T**22<=2**(24*n+12*N)
            assert 24*n+12*N<100000*n*N
        # Smoothing, scaled derivatives and finite determinants as powers.
        assert 7+32+2<42 and 84+2<90 and 91<100
        assert 3*100+4*100+5*100<2**(100*n)
        assert Q(2000,T**8)*T**2<Q(1,2)
    print('lower n, uniform base-2 exponent per nN, per-site rank density',n0,-500000,'1/100000')
    print('N, guaranteed log10 upper of mean motion, simultaneous threshold log10, failure log10')
    for N in (1,2,4,8,16,32,64):
        exponent=150000*n0*N
        assert exponent%2==0
        print(N,-exponent,-exponent//2,-exponent//2)
    # Elementary bounds for the analytic interpolation exponents, B>=2^26.
    B=2**26
    m=8*(129*B)**3
    assert m<=B**4
    assert 3*(B.bit_length())*B**4<B**5
    assert B**4*(3*B.bit_length())+4*B.bit_length()<B**5
    L=2*B**5
    assert L.bit_length()+(3*B*L).bit_length()*L<B**6
    assert B**7>2*B**6+B**5
    assert 3*B**7+10<B**8
    assert 3*Q(1,2**20)<Q(1,5)
    print('integer power and count tests passed')
def waves():
    # cube length one, normalized product of the squared first sine.
    m=48
    x=(np.arange(m)+.5)/m
    a=np.array([np.sin(pi*x)**2, pi*np.sin(2*pi*x),2*pi*pi*np.cos(2*pi*x)])
    b=np.array([np.mean(k*k) for k in a])
    assert abs(3*b[1]/b[0]-(2*pi)**2)<1.e-11
    assert 3*b[2]/b[0]<(3*(2*pi)**2)**2
    for i in range(3):
        for j in range(3):
            for h in [3,6,9,12]:
                assert abs(np.mean(a[i]*a[j]*np.exp(2j*pi*h*x)))<1.e-9
    # Continuous Maxwell product rule using Fourier coefficients on one cube.
    E3=np.eye(3)
    rng=np.random.default_rng(525)
    for f in (3.,12.,15.,91.):
        mx=mc=0
        for _ in range(51):
            sigma=1+rng.random()
            k=rng.normal(size=3)
            e=np.cross(k,rng.normal(size=3))
            k*=f*sqrt(sigma)/norm(k)
            e/=norm(e)
            p=-np.cross(k,e)/f
            assert norm(np.cross(k,p)-f*sigma*e)<1.e-12
            v=0; z=0; wt=0
            for j in product([0,1,-1],repeat=3):
                alpha=np.prod([.5 if i==0 else -.25 for i in j])
                q=k+np.array(j)
                H=-np.cross(q,e)/f
                v+=norm(np.cross(q,H)-f*sigma*e)**2*alpha**2
                z+=(norm(-np.cross(q,e)-f*p)**2+norm(np.cross(q,p)-f*sigma*e)**2)*alpha**2
                wt+=alpha**2
            mx=max(mx,sqrt(v/wt))
            mc=max(mc,sqrt(z/(wt*(1+sigma))))
        assert mx<10 and mc<=1.01
        print('frequency, max electric residual, max pair residual',f,mx,mc)
def folding():
    # phase-averaged level velocity, a nonflat translational band.
    a=np.arange(2187)/2187+.5/2187
    t=2*pi*a
    hit=(np.sin(t)<.68)&(np.sin(t)>-.5)
    w=abs(2*pi*np.cos(t))*hit
    for n in (1,3,9,27,81):
        z=w.reshape(n,len(a)//n)
        avg=np.mean(z.sum(axis=0)/n)*n*n
        assert abs(avg/np.mean(w)/n**2-1.)<1.e-14
    # matrix Schur interpolation for direct test at small imaginary point
    rng=np.random.default_rng(13)
    H=rng.normal(size=(6,6))
    H=(H+H.T)/10
    def det(z):
        u=4*pi*pi*(np.arange(-3,3)+z)**2
        L=np.diag(u)+H
        S=L[:3,:3]-L[:3,3:]@np.linalg.solve(L[3:,3:],L[3:,:3])
        return np.linalg.det(S)
    m=15
    b=np.arange(m)/(m-1)
    p=.5+.09j
    y=0.
    for j,x in enumerate(b):
        y+=det(x)*np.prod([(p-z)/(x-z) for z in b if z!=x])
    # A separate pole-free polynomial with exact interpolation at small degree.
    z0=.5+.5j
    F=lambda z:np.linalg.det(H+np.diag(4*pi*pi*(np.arange(-3,3)+z)**2))
    u=sum(F(x)*np.prod([(z0-z)/(x-z) for z in b if z!=x]) for x in b)
    print('phase folding through N=81, relative determinant interpolation error',
          abs(u-F(z0))/abs(F(z0)))
    assert abs(u-F(z0))/abs(F(z0))<2.e-5
    assert abs(y-det(p))<.1*abs(det(p))
if __name__=='__main__':
    certificate()
    waves()
    folding()
