"""Finite-transfer and finite-geometry diagnostics for Sections 4S and 4T.
Parameter continuation here uses the Taylor map without a conjugation of c.
"""
import math
import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq
from stealth import cells,cutoff,monodromy,J

def volume():
    r=.125
    for n in (7,9,12,32,64,120):
        m=1+2*int(n/(2*np.pi))
        d=n-m
        def lv(m,R):return -gammaln(m/2+1)+m/2*np.log(np.pi)+m*np.log(R)
        lp=lv(d,1.e-5*np.sqrt(n))+lv(m,r*np.sqrt(n))-n*np.log(2*r)+n
        assert lp<-n
        print('volume: n dim log small-ball bound',n,d,lp)

def flux(b):
    # Large compared with one wavelength. Feasible in small volumes.
    n=2048
    a=.005
    l,j,r=300,1024,1748
    q=2*np.pi*np.fft.fftfreq(n)
    coef=[cutoff(q)*(-1j*q)**(m-1)/math.factorial(m) for m in range(2,11)]
    def solve(A):
        c=a*Y+0j
        for _ in range(14):
            v=sum(u*np.fft.fft(.5*((c+A)**m+(c-A)**m)) for m,u in enumerate(coef,2))
            v=a*Y-np.fft.ifft(v)
            if np.max(abs(v-c))<1.e-16:break
            c=v
        return v
    rng=np.random.default_rng(29411414)
    Y=np.fft.ifft(np.fft.fft(rng.standard_normal(n))*(abs(q)>1)).real
    Y*=.118/max(abs(Y))
    X=rng.uniform(-.48,.48,n)
    A=a*(1.5+X)
    D=(1+.001*abs(np.arange(n)-j))**-2
    D[:l]=0;D[r:]=0
    def W(E):return -.009 if not b else -b*16*E
    def T(E,z):
        B=A+a*z*D
        c=solve(B)
        M=cells(B[l:r],c[l:r],b,E,W(E))
        L=monodromy(M[:(j-l)])
        R=monodromy(M[(j-l):])
        return L,R
    def G(E,z):
        L,R=T(E,z)
        return L[0,1]*R[0,1]/(R@L)[0,1]
    def disc(E,z):
        L,R=T(E,z)
        return (R@L)[0,1].real
    E0=.136
    m=round(np.sqrt(E0-2*W(E0))*(r-l)/np.pi)
    def energy(x):
        return (((m+x)*np.pi/(r-l))**2+2*(0 if b else W(1.)))/(1+2*b*16)
    def find(z):
        return brentq(lambda E:disc(E,z),energy(-.425),energy(.425),xtol=1.e-16)
    E=find(0)
    for tau in (2.e-5,.002,.01):
        ratio=[]
        for P in T(E,1j*tau):
            form=(P.conj().T@J@P-J)/(2j*tau)
            ev=np.linalg.eigvalsh(form)
            ratio.append(ev[0]/(a*W(E)**2*(r-l)/2))
            assert ev[0]>0.
        m0=-G(E,1j*tau)
        assert m0.imag>0.
        print('b E tau left and right flux minima scaled, tau Im(-G)',b,E,tau,*ratio,tau*m0.imag)
    h=.00001
    slope=(find(h)-find(-h))/(2*h)
    po=-G(E,1j*h)*h
    gamma=1.e-9
    ue=gamma*G(E+1j*gamma,0).imag
    print('slope, weighted residue, energy residue',slope,slope*po.imag,ue)
    assert slope>0 and abs(slope*po.imag-ue)<1.e-4*ue
    # Local half-disk Poisson bound at iR/2 via -(z/R+R/z).
    rad=.01
    assert .5*rad*(-G(E,1j*.5*rad)).imag >= po.imag*.99
    v=np.linspace(-.5,.5,10001)
    w=np.divide(1.,2.25*v*v+(1.+v*v)**2)
    assert min(1.5*(1.-v*v)*w)>.5
    for m in (16,128,2048,2**24,2**50):
        t=m**(1/32)
        eta=m**(-1/8)
        h=m**(-1/16)
        assert np.log1p((eta*np.exp(t))**2)<=3*t
        assert np.log1p((eta/h)**2)<=(eta/h)**2
    print('kernel and determinant scale inequalities passed')
def cube():
    rng=np.random.default_rng(992)
    for n in [3,5,9,15]:
        d=(1+.8*np.arange(n))**-2
        # uniform cube projection, using sampling on the incoming faces
        M=12000
        X=rng.uniform(-.5,.5,(M,n))
        I=rng.choice(n,M,p=d/d.sum())
        X[np.arange(M),I]=-.5
        length=np.min((.5-X)/d,axis=1)
        check=d.sum()*length.mean()
        assert abs(check-1.)<.04
        print('projection Jacobian times mean length',n,check)
if __name__=="__main__":
    volume()
    flux(0.)
    flux(.005)
    cube()
