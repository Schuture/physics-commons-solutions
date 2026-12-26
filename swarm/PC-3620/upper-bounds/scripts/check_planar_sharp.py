#!/usr/bin/env python3
"""Smooth affine-periodic extensions, propagation and estimates without logarithmic losses."""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from math import pi,sqrt
import numpy as np
import scipy.linalg as la
import scipy.integrate as integrate
from scipy.linalg import expm
rng=np.random.default_rng(896655)
stats={}
def check(label,a,b,tol=1e-10):
    assert a<=b+tol*max(1,abs(b)),(label,a,b)
    n,m=stats.get(label,(0,0))
    stats[label]=(n+1,max(m,a/b if b>1e-14 else 0))
def eq(label,v,w,tol=1e-10):
    check(label,la.norm(v-w),tol*max(1.,la.norm(w)),tol=1e-14)
def d(p):
    return np.sqrt(1-p*p)
def G(p):
    return 1/np.sqrt(2*d(p))
def gp(p):
    return -p/d(p)
def bump(w):
    s=np.clip(abs(w)-2,0,1.)
    return 1-s**3*(10-15*s+6*s*s)
def corr(alpha,w,h):
    w=(w+4)%8-4
    # exactly rationalized second difference, safe at h << 1
    return -bump(w)*w*w/(d(alpha)**2*(d(alpha+h*w)+d(alpha)+h*w*gp(alpha)))
def ext(alpha,p,h):
    return d(alpha)+gp(alpha)*(p-alpha)+h*h*corr(alpha,(p-alpha)/h,h)
def adj(A):
    return A.conj().T
def nrm1(A):
    return la.svdvals(A).sum()
def herm(n):
    k=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=(k+adj(k))/2
    return A/la.norm(A,2)
def partitions():
    n=32768
    for h in [2**-24, .00007,.001,.0035]:
        for a in [-.4,-.28,.01,.3,.4]:
            p=a+h*rng.uniform(-2.,2.,n)
            eq('matches dispersion',d(p),ext(a,p,h),1e-14)
            y=np.arange(n)*8./n
            coeff=np.fft.fft(corr(a,y,h))/n
            z=np.fft.fftfreq(n)*n
            check('Fourier moment of extension',np.dot(z*z,abs(coeff)),2**14)
            for l,b in [(1,32),(2,128),(3,2048)]:
                check('extension derivative mean square '+str(l),la.norm((1j*z*2*pi/8)**l*coeff),b)
            for T in [0.1,12,2000]:
                u=h*rng.uniform(-T,T,n)
                eps=1e-6
                # d(alpha) cancels from the phase exactly
                tw=lambda c:u*gp(c)+h*h*(corr(c,y+u/h,h)-corr(c,y,h))
                diff=abs((tw(a+eps)-tw(a-eps))/(2*eps))
                check('center slope',1.,np.min(diff/np.maximum(abs(u),1e-24))/.5)
    pts=rng.uniform(-2500,2500,size=n)
    chi=lambda x:np.cos(pi/2*np.clip(abs(x),0,1))*(abs(x)<1)
    eq('isometric windows',chi(pts-np.floor(pts))**2+chi(pts-np.ceil(pts))**2,np.ones(n))
    for delta in [1e-4,.01,.15,1.7,4.]:
        s=pts[:,None]-np.floor(pts[:,None])+np.arange(-7,8)
        v=((chi(s)-chi(s+delta))**2).sum(axis=1)
        check('window shift',v.max(),min(4.,16*delta**2))
def morawetz():
    # Fourier-variable matrices for the conjugate multiplier.
    # Test both the actual coefficient size and larger stress cases.
    n=61
    k=np.arange(n)-n//2
    A=np.arctan(k*pi/4)
    win=(1+(k*pi/4)**2)**(-.5)
    dt=k[:,None]-k[None,:]
    for phi in [.02,.15,.4,.7]:
        for fac in [2**-24,2**-18,.0001,.001]:
            h=phi*fac
            a,b=.55*phi,.45*phi
            g=gp(a)+gp(b)
            w=np.arange(4096)*8/4096
            u=np.fft.fft(corr(a,w,h)+corr(b,w+.3,h))/4096
            V=h*h*u[dt]
            K=1j*V*(A[None,:]-A[:,None])
            M=K/win[:,None]/win[None,:]
            check('weighted periodic commutator',la.norm(M,2),2**18*h*h)
            check('sampled positivity',.125*phi*h,la.eigvalsh(abs(g)*h*np.eye(n)+M)[0])
    for t in [1,100,10**6]:
        x=rng.uniform(-t,t,100000)
        y=x+rng.uniform(-100,100,100000)
        lhs=abs(np.arctan(x)-np.arctan(y))*np.hypot(1,x)*np.hypot(1,y)
        check('arctangent difference',np.max(lhs/(1+(x-y)**2)),pi)
    # Free transport exact collapse bound paired with a Gaussian.
    for v in [.001,.04,.2,.63]:
        for t in [1.,50.,2000.]:
            h=v/20
            # integral of the translated weight along the orbit
            length=(np.arctan(t*h*v/2)-np.arctan(-t*h*v/2))/(h*v)
            check('free integrated positive commutator',length,pi/(h*v))
            # shifted Gaussian in Fourier coordinate x, evaluate x integral
            # after expanding the time square into a correlation
            val=2*sqrt(pi)*integrate.quad(lambda s:(t-s)*np.exp(-.25*(s*v)**2),0,min(t,40/v))[0]
            check('free smoothing dual (Gaussian)',val,8*pi*t*sqrt(pi)*(1+h*h*.5)/(h*v))
def fourier_exchange():
    for repeat in range(50):
        R=10.0**rng.uniform(-3,-.4)
        K=rng.uniform(.01,25,size=4)
        z=rng.normal(size=4)+1j*rng.normal(size=4)
        p=rng.uniform(-1.,1.)
        n=4096
        y=np.arange(n)*4/n-2
        # trigonometric version, 4-periodic on [-2,2]
        f=lambda x:np.exp(1j*x[...,None]*K)@z
        a=np.clip(2-abs(y),0,1)
        b=a*(f(np.array(p))-f(p-R*y))
        coeff=np.fft.fft(b)/n
        m=np.fft.fftfreq(n)*n
        check('variation Fourier series bound',np.sum(abs(coeff)),32*R*np.dot(abs(z),K))
        q=rng.integers(n//4,3*n//4,4)
        vals=np.exp(2j*pi*q[:,None]*m[None,:]/n)@coeff
        eq('Fourier product reconstruction',vals,f(np.array(p))-f(p-R*y[q]),2e-11)
    for n in [1,4,13,40,120]:
        L=2.**(n-1)
        a=(2.**np.arange(n))/L
        M=L*np.outer(a,a)
        test=np.minimum(1.,M)/np.sqrt(M)
        check('dyadic geometric summation',test.sum(axis=1).max(),8.)
def rect_dynamics():
    # two lifts from the physical space to two direct sums
    for rep in range(70):
        n=8
        J=la.qr(rng.normal(size=(2*n,n)),mode='economic')[0]
        U=la.qr(rng.normal(size=(3*n,n)),mode='economic')[0]
        H1,H2=herm(n),herm(n)
        A,B=herm(2*n),herm(3*n)
        X=herm(3*n)[:2*n,:]
        V=adj(J)@X@U
        def Yt(T,H,K,W):
            u,P=la.eigh(H)
            v,Q=la.eigh(K)
            w=T*(u[:,None]-v[None,:])
            return P@((adj(P)@W@Q)*T*np.sinc(w/(2*pi))*np.exp(.5j*w))@adj(Q)
        T=10**rng.uniform(-2,1.3)
        E=lambda h:Yt(h,H1,H2,V)-adj(J)@Yt(h,A,B,X)@U
        D1=la.norm(expm(-1j*T*A)@J-J@expm(-1j*T*H1))
        D2=la.norm(expm(-1j*T*B)@U-U@expm(-1j*T*H2))
        check('rectangular exponential contraction',D1,T*la.norm(A@J-J@H1))
        check('lifted interaction difference',nrm1(E(2*T)),2*nrm1(E(T))+(D1+D2)*la.norm(Yt(T,A,B,X)))
        check('compressed Hilbert-Schmidt',la.norm(V),la.norm(X))
def powers():
    for j in [0,1,5,11,30,80,150,300]:
        T=2.**j
        r=1/sqrt(T)
        phis=[2.**i*r for i in range(1,4+j//2) if 2.**i*r<4.01]
        H=0.
        W=0.
        for phi in phis:
            S=T
            while S>=1:
                H+=(T/S)*(S**.75+sqrt(S/phi)+phi*S)*min(S*sqrt(phi),sqrt(S/phi))
                S*=.5
            W+=sqrt(T/phi)
        check('dyadic trace error sum',H,512*T**1.5)
        check('dyadic square norm sum',W,8*T**.75)
    check('energy windows',sum((2*j+1)*2**(-.5*j) for j in range(300)),32.)
if __name__=='__main__':
    partitions()
    morawetz()
    fourier_exchange()
    rect_dynamics()
    powers()
    print('Equality ratios use error divided by tolerance.')
    for k,(n,m) in sorted(stats.items()):
        print(f'{k:46s} n={n:5d} max ratio {m:.8g}')
    print('PASS')

def margins():
    check('periodic weighted correction',2*pi*(1+(pi/4)**2)*2**14,2**18)
    check('arctan cost',2**18*2**-24,1/8)
    check('slope variation',128*2*2**-24,.5)
    check('moments',2048*2*(8/(2*pi))**3,2**14)
    check('cutoff third derivative',60*9+3*6*6+3*2*2+4,2048)
    check('Fourier product cost',2*32*2**6*2**14,2**30)
    check('full commutator budget',(2**30+2**20)*8+2**12,2**40)
    check('integrated transfer estimates',2**39*4*2+16,2**44)
    check('intertwining estimate',2*2**22+2**11*2**12,2**28)
    check('lifted time integral',8*pi*2**16*2**24,2**48)
    check('mixed bound per interval',2*2**28*2**24,2**54)
    check('mixed summation estimate',16*(1+3)+24+5+20,512)
    check('rank estimate',64*(1024*2**76+32*2**79),2**96)
    check('final comparison',2**96,2**144/32)
if __name__=='__main__':
    old=set(stats)
    margins()
    for k in sorted(set(stats)-old):
        print(f'{k:46s} n={stats[k][0]:5d} max ratio {stats[k][1]:.8g}')
    print('MARGINS PASS')
