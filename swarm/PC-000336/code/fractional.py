#!/usr/bin/env python3
"""Small numerical tests of the separated-site proof. No numerics in theorem."""
import numpy as np
import scipy.linalg as la
from math import exp, expm1, pi,log,log10,sqrt,ceil,log2
s=.75
C=4/(1-s)
r0=6

def logcost(d,F,V,A,w):
    gamma=4*pi*d
    q=(A-w)/4
    h=16*F+4*r0/(pi*q)
    D=6*r0*s/(s-3/r0)*(1+2*A*h)**3
    B=F*V/(2*d)
    lam=3*s*gamma*A/4
    x=exp(-lam)
    a=-expm1(-lam)
    hsum=24*(1+x)/a**3+2/a
    return log(C*D)+s*log(B)-s*gamma*(A-w-q-A/4)+log(hsum)

def getA(d,F,V):
    return 2*ceil(8*ceil(log2(F/d))/d)+1

def calc():
    for d,F,V in [(1/4000,1,3),(1/500,1,8),(.05,1,.5),(.00001,10,.01),(1e-7,1e5,.0001)]:
        A=getA(d,F,V)
        a=s*pi*d
        print('d=%g F=%g V=%g'% (d,F,V))
        print('  log10 probability limit w=.64, A=1: %.8f'%((-log(2)-logcost(d,F,V,1,.64))/log(10)))
        print('  A=%d, w=A/2, full occupation, log cost %.5g'%(A,logcost(d,F,V,A,A/2)))
        print('  max-norm tail length %.9g; lower DOS %.9g'%(6/a,1/(2*F*V*A**3)))
        assert a-(1+s)*a/3-2*a/8 > a/8
        assert .5/(C*(1-.5))*.5*3**s<.5
        assert 2*sqrt(3)/A<d
        assert logcost(d,F,V,A,A/2)<=-log(2)
    # Exact multiplicity under max norm. Test shell sum, using direct integer lattice.
    for lam in (.005,.2,2,5):
        z=exp(-lam)
        h=24*(1+z)/(1-z)**3+2/(1-z)
        k=np.arange(1,int(50/lam)+5)
        assert abs(np.dot(24*k*k+2,np.exp(-lam*(k-1)))-h)<1e-10*h

def cm(rng,*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def herm(rng,n):
    T=cm(rng,n,n)
    return (T+T.conj().T)/2
def check_boole(rng,n=16):
    err=0
    for _ in range(64):
        e=np.sort(rng.normal(size=n))
        a=rng.random(n)
        z=rng.uniform(.1,10)
        u=np.sqrt(a)
        plus=la.eigvalsh(np.diag(e)+np.outer(u,u)/z)
        minus=la.eigvalsh(np.diag(e)-np.outer(u,u)/z)
        assert np.all(plus>=e-1e-12) and np.all(minus<=e+1e-12)
        err=max(err,abs((plus-minus).sum()*z/(2*a.sum())-1))
    assert err<1e-12
    print('Boole tails by interlacing, max relative error %.3g'%err)
def check_inverse(rng,n=4,b=5):
    # Feshbach reduction in the full pencil and site Schur row identity at one f.
    N=3*n*b
    H=herm(rng,N)
    U=cm(rng,n*b,N)/sqrt(N)
    f=.612
    eta=1/rng.random(n)
    G0=la.inv(H)
    K=f*U@G0@U.conj().T
    A=np.diag(eta.repeat(b))-K
    T=la.inv(A)
    Full=la.inv(H-f*(U.conj().T/np.repeat(eta,b))@U)
    red=G0+f*G0@U.conj().T@T@U@G0
    R=la.inv(A[b:,b:])
    Ti=la.inv(A[:b,:b]-K[:b,b:]@R@K[b:,:b])
    e=max(la.norm(red-Full),la.norm(T[:b,:b]-Ti),la.norm(T[:b,b:]-Ti@K[:b,b:]@R))
    assert e<1e-9
    print('pencil and site Schur absolute error %.3g'%e)
    X=K[:b,:b]+K[:b,b:]@R@K[b:,:b]
    vals,V=la.eigh(X)
    a=cm(rng,b);b0=cm(rng,b)
    a/=la.norm(a);b0/=la.norm(b0)
    eta=1/rng.uniform(size=30000)
    c=(a.conj()@V)*(V.conj().T@b0)
    estim=np.mean(np.abs((1/(eta[:,None]-vals))@c)**s)
    assert estim<C
    print('sampled moment %.5g, bound %.5g'%(estim,C))
def check_local(rng):
    # Test the weighted low-frequency inequality independently, with rough epsilon.
    N=12
    m=np.fft.fftfreq(N)*N
    q=np.stack(np.meshgrid(m,m,m,indexing='ij'),axis=-1)
    qn=la.norm(q,axis=-1)
    U=cm(rng,N,N,N,2,3)
    S=rng.uniform(1,16,size=(N,N,N))
    V=U.copy();V[:,:,:,1,:]*=S[:,:,:,None]
    fft=lambda x:np.fft.fftn(x,axes=(0,1,2),norm='ortho')
    w=fft(U);v=fft(V)
    mass=np.vdot(w,v).real**.5
    rat=0
    for k in [1,2,4,8,10]:
        high=qn>k
        a=4*la.norm(w[~high])
        b=4*la.norm(np.cross(q[high,None,:],w[high]))/k
        c=la.norm((q[high,None,:]*v[high]).sum(axis=-1))/k
        assert mass<=a+b+c
        rat=max(rat,mass/(a+b+c))
    print('weighted local Fourier test max ratio %.5g'%rat)

def check_paths(rng,n=5,b=3):
    # Strongly fluctuating on-site Hermitian matrices, weak long-range links.
    K=np.zeros((n*b,n*b),complex)
    for i in range(n):
        K[i*b:i*b+b,i*b:i*b+b]=herm(rng,b)+2*np.eye(b)
    W=np.zeros((n,n))
    for i in range(n):
        for j in range(i):
            Z=cm(rng,b,b)*2e-5*exp(-abs(i-j))
            W[i,j]=W[j,i]=sum(la.svdvals(Z)**s)
            K[i*b:i*b+b,j*b:j*b+b]=Z
            K[j*b:j*b+b,i*b:i*b+b]=Z.conj().T
    assert max((W*C).sum(axis=1))<.5
    # Monte Carlo matrix elements versus all paths upper majorant.
    vals=np.zeros((n,n))
    for _ in range(4096):
        A=np.diag(1/np.repeat(rng.uniform(size=n),b))-K
        vals+=abs(la.inv(A)[::b,::b])**s/4096
    bound=C*la.inv(np.eye(n)-C*W)
    ratio=vals/bound
    print('path test maximum ratio %.5g'%ratio.max())
    assert ratio.max()<1
    # integration of singular value counting bound
    for z in [1,3,10]:
        from scipy.integrate import quad
        val=quad(lambda y:s*y**(s-1)*(1+z*y**(-1/r0))**3,0,1,epsabs=1e-3)[0]
        assert val <= s/(s-3/r0)*(1+z)**3
if __name__=='__main__':
    calc()
    rng=np.random.default_rng(420311)
    check_boole(rng);check_inverse(rng);check_local(rng);check_paths(rng)
