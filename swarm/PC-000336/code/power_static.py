"""Small tests of localized projections and of power bookkeeping.
The electrostatic model in this script is a diagnostic, not a replacement for Maxwell.
"""
from math import pi,log,log2,exp,sqrt,ceil,comb
from fractions import Fraction as Q
from itertools import product
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
rng=np.random.default_rng(242026)
def smooth():
    # Translation-average kernel is radial and compactly supported.
    # Use the analytic spherical integral here and compare a direct average.
    q,w=np.polynomial.legendre.leggauss(32)
    r=(q+1)/2
    t=np.arange(24)*pi/12
    P=np.zeros((len(q),len(t),3))
    P[:,:,0]=(1-q[:,None]**2)**.5*np.cos(t)[None,:]
    P[:,:,1]=(1-q[:,None]**2)**.5*np.sin(t)[None,:]
    P[:,:,2]=q[:,None]
    x=(P[None,:,:,:]*r[:,None,None,None]).reshape(-1,3)
    a=(3*w[:,None,None]*r[:,None,None]**2*w[None,:,None]*np.ones((1,1,len(t)))/(4*len(t))).ravel()
    assert abs(sum(a)-1)<1e-10
    def K(x):
        radius=norm(x,axis=-1)
        v=x/radius[...,None]
        return (np.eye(3)-3*v[...,None]*v[...,None,:])/(4*pi*radius[...,None,None]**3)
    maxerr=0
    for j in [2.5,4,6,9,12]:
        y=rng.normal(size=3)
        y*=j/norm(y)
        cons=K(y)
        val=np.einsum('r,rij->ij',a,K(y+x))
        maxerr=max(maxerr,norm(val-cons)/norm(cons))
    print('spherical average relative error',maxerr)
    assert maxerr<1e-8
    # Twice averaging a Newton potential by radius-one balls. The mass density
    # of the convolution is radial, proportional to intersected volume.
    def mass(r):
        return quad(lambda t:3*t**2*(4+t)*(2-t)**2/16,0,min(2,r))[0]
    d=quad(lambda r:abs(1-mass(r)),0,2)[0]
    assert d<2 and abs(mass(2)-1)<1e-12
    print('L1 gradient norm of cut Newton kernel with radius 1',d)
def decay():
    # Example dyadic truncation: covariance of independent inputs after local averaging.
    x=rng.normal(size=(100,2048))
    def av(x,r):
        return sum(np.roll(x,i,axis=1) for i in range(-r,r+1))/(2*r+1)
    maxratio=0
    for r in (1,3,7):
        z=av(x,r)
        for s in (10,20,40):
            # d=1 version
            a=norm(av(z,s))/norm(z)/sqrt((4*r+1)/(2*s+1))
            maxratio=max(maxratio,a)
            assert a<1
    print('one-dimensional finite dependence smoothing bound, largest ratio',maxratio)
    ratios=[]
    for i in range(26):
        for c in (1.,1.1,1.5,1.999):
            R=2**i*c
            A=sum((1. if j==0 else 2**(1-j))*min(1,(2**(j+1)/R)**1.5) for j in range(180))
            ratios.append(R*A)
    print('dyadic locality sum, largest constant',max(ratios))
    assert max(ratios)<40
    # One full-space gradient symbol, its smoothing, and a compact potential.
    k=rng.normal(size=(300,3))
    p=k/norm(k,axis=1)[:,None]
    y=rng.normal(size=p.shape)
    for R in (.1,.5,1,4):
        r=R*norm(k,axis=1)
        t=3*(np.sin(r)-r*np.cos(r))/r**3
        assert max(abs(t))<=1
        low=(y*p).sum(1)[:,None]*p*t[:,None]**2
        grad=-1j*(y*k).sum(1)*(1-t**2)/norm(k,axis=1)**2
        high=1j*k*grad[:,None]
        assert norm(low+high-(y*p).sum(1)[:,None]*p)<1e-12
        v=1j*np.cross(k,y)*((1-t**2)/norm(k,axis=1)**2)[:,None]
        assert norm(v)<=4*R*norm(y)
        assert norm(1j*np.cross(k,v)-(1-t*t)[:,None]*(y-(y*p).sum(1)[:,None]*p))<1e-12
    print('Fourier gradient and curl identities passed')
def visibility():
    # Discrete matrix calculation with tetrahedron compression. The diagonal
    # models the constant response of balls. Dipoles between distinct parents
    # carry the small volume. Test proper marginals, path cancellation and tail.
    for m in (3,4,5):
        chi=np.array(list(product((0.,1.),repeat=m)))
        W=(2*chi-1).prod(1)/2**m
        for j in range(m):
            assert np.max(abs(W@(np.delete(chi,j,axis=1))))<1e-12
        X=np.arange(m)[:,None]*np.array([[5,0,0]])+rng.uniform(-.01,.01,(m,3))
        G=np.zeros((3*m,3*m))
        for i in range(m):
            for j in range(m):
                if i!=j:
                    x=X[j]-X[i]
                    v=x/norm(x)
                    G[3*i:3*i+3,3*j:3*j+3]=(np.eye(3)-3*np.outer(v,v))/(4*pi*norm(x)**3)
        assert norm(G,2)<1
        I=np.tile(np.eye(3),(m,1))
        coef=[]
        for b in [.1,.5,1]:
            X0=chi.repeat(3,1)[:,:,None]*I
            B=G*b**3
            for length in range(m):
                # Exactly length many nonlocal factors, change in sign expectation.
                H=np.einsum('ij,nij->n',I,X0)*b**3/(3*m)
                weight=W@H/b**(3*(length+1))
                if length<m-1:assert abs(weight)<1e-13
                else:coef.append(weight)
                X0=-chi.repeat(3,1)[:,:,None]*(B@X0)
        assert coef[0]>0 and max(coef)<1.00001*min(coef)
        print('parent count',m,'normalised leading coefficient across 3 dilutions',*coef)
def constants():
    for m in (3,4,6,25,100):
        S=10**4*m;R=4*m*S
        c=Q(1,2**(16*m)*60*R**3*10**(9*m)*(16*(2*m*S)**3)**(m-1))
        D0=Q(1,2**((c.denominator-1).bit_length()+m+10))
        D=D0/6
        assert 2**(m+1)*D/(1-2*D)<c/2
        beta=Q(1,10**50)*D0**2
        z0=c*(D*beta**3)**m/4
        a0=(z0.denominator-1).bit_length()
        Ulog=(10+a0)*200
        assert Ulog>10000 and (10+a0)*103> (beta.denominator**3).bit_length()
        print('m, -log2 D0, first-attempt -log2 z and log2 U',m,D0.denominator.bit_length()-1,a0,Ulog)
    assert 4*(4*pi/3)*.001**3/(4*pi/3/8**3)<1
    for L in [10**4,10**7,10**10,10**16]:
        lim=10+log2(10**24)+1+(3*331+16)*L
        # log2 L0 <= 24+2 log2(U + O(log U))
        assert lim<L**3 and 26+2*L<3*L
        assert (L/2-16)*log(2)>log(5000*L)
        assert 24+126-3*256 < -300
        assert -400+4 < -331
        assert (32+36+256)+7==331
    print('response, packing scales, probability exponents passed')
if __name__=='__main__':
    smooth();decay();visibility();constants()
