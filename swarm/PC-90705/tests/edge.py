"""Floating point diagnostics for the hyperbolic convolution equations.
The finite cutoff and grid here do not give certified solutions."""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from math import pi, log
def khat(n,r,u):
    a=np.tanh(u)
    return np.exp(-(r-n)*u)*(a+1/r)/(a+1/n)
def B(n,x):
    def integrand(k):
        return khat(n,n+1,k/2)/(2*pi*np.cosh(k/2))
    return quad(integrand,0,90,weight='cos',wvar=x,epsabs=1.e-14,
                   epsrel=1.e-13,limit=300)[0]
print('n   x    B_n(x)      x^4 B_n(x) / (3 n^2 / 8 pi)')
for n in [2,5,9]:
    u=np.linspace(0,3,256)
    for r in range(n+1,n+30):
        rhs=(1-1/r**2)*(khat(n,r+1,u)+khat(n,r-1,u))/(2*np.cosh(u))
        assert np.max(abs(khat(n,r,u)-rhs))<1.e-14
    for x in [1.,10.,30.,80.,120.]:
        e=B(n,x)
        val=x**4*e/(3*n*n/(8*pi))
        assert 0<e<=B(n+1,x)+1.e-12
        print(f'{n:2d} {x:5.1f} {e:.9e}  {val:.9f}')
    assert abs(val-1)<.04
print('source error  N    N^2*sup |exact - proxy|')
for N in [4,8,32,256,2048]:
    w=np.linspace(0,1,65000)
    a=np.power((1-w)/(1+w),N)
    e=N*N*np.max(np.exp(-2*N*w)-a)
    print(N,round(e,9))
    assert 0<e<.25

def check(m,L,R=25):
    # Work in x coordinates, extrapolate right / left by nearest samples.
    dx=.1
    x=np.arange(-155,156)*dx
    sh=1/(2*np.cosh(pi*(x[:,None]-x)))
    dsh=-pi*np.tanh(pi*(x[:,None]-x))*sh
    S=sh*dx
    row=.5-S.sum(axis=1)
    # include the mass missing on each side
    left=dx*np.sum(1/(2*np.cosh(pi*(x[:,None]-x[0]+np.arange(1,157)*dx))),axis=1)
    S[:,0]+=left
    S[:,-1]+=row-left
    D=dsh*dx
    D[:,0]+=-sh[:,0]-.5*dx*dsh[:,0]
    D[:,-1]-=D.sum(axis=1)
    d=2*np.exp(-pi*x)
    d2=np.minimum(d,2*np.exp(pi*(2*L+x)))
    r=np.arange(R+2)
    upper=2*np.log(r+1)
    theta=pi/(m+2)
    lower=2*np.log(np.maximum(1,r-m+1))
    lower[:m]=2*np.log(np.sin(theta*(r[:m]+1))/np.sin(theta))
    source=np.zeros((R,x.size))
    def solve(q):
        source[m-1]=q
        h=upper[:,None]+np.zeros((1,x.size))
        for j in range(1800):
            p=(h[2:]+h[:-2])@S.T-source
            new=np.logaddexp(0,p)
            h[1:-1]=new
            h[-1]=upper[-1]+(R+1)/(R+2)*(h[-2]-upper[-2])
        assert np.min(h-lower[:,None])>-.005 and np.max(h-upper[:,None])<1.e-8
        return h
    h=solve(d)
    g=solve(d2)
    delta=g-h
    assert np.min(delta)>-1.e-10
    q=-np.expm1(-h)
    right=x>-L
    cost=dx*d@h[m]
    extra=dx*d[right]@delta[m,right]
    assert extra>0
    assert abs(cost-3*m/(m+2)*pi/6)<.001
    W=np.zeros_like(h)
    W[1:-1]=(h[2:]+h[:-2])@D.T
    W[m]+=pi*d
    W*=q
    # Compare finite-Green boundary terms for the first few r.
    # Here D is a coarse-grid approximation of the continuum derivative.
    M=m+2
    boundary=dx*(W[M,right]@(S@delta[M+1])[right]
                  -delta[M,right]@(S@W[M+1])[right])
    assert boundary>0
    print(f'{m:2d}  {L:3.1f}  {cost:.8f}  {3*m/(m+2)*pi/6:.8f}    {extra:.7g}  {boundary/(pi*extra):.6g}')
print('finite grid (illustrative): m L   one-edge integral   target   interaction   Green ratio')
for m in [1,2,3]:
    for L in [1.5,2.5]:
        check(m,L)
print('PASS')

