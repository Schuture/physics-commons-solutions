#!/usr/bin/env python3
"""Checks of the homogeneous and two-scale vector identities in low-fields.md.
A pseudospectral cell is used for algebra/Sobolev tests, not for the random
finite-range hypothesis of the theorem. The cell has inversion and cubic symmetry.
"""
from math import exp, sqrt, pi, log
import numpy as np
from scipy.fft import fftn, ifftn, fftfreq
from scipy.linalg import norm
from scipy.integrate import quad

def ft(x):
    return fftn(x,axes=(0,1,2))
def it(x):
    return ifftn(x,axes=(0,1,2))
def rms(x):
    return norm(x)/np.prod(x.shape[:3])**0.5
def dot(x,y):
    return (x*y).sum(axis=-1,keepdims=True)
def pk(x,k):
    q=dot(k,k)
    return it(k*dot(k,ft(x))/np.where(q==0,1.,q))
def curl(x,k):
    return it(1j*np.cross(k,ft(x)))
def grad(x,k):
    return it(1j*k*ft(x))
def check_correctors(n=19):
    K=2*pi*np.stack(np.meshgrid(*[fftfreq(n)]*3,indexing='ij'),-1)
    KK=dot(K,K)
    lap=np.where(KK==0,np.inf,KK)
    theta=2*pi*np.arange(n)/n
    co=np.stack(np.meshgrid(*[np.cos(theta)]*3,indexing='ij'),-1)
    e=1.6+.13*co.sum(-1,keepdims=True)+.18*co.prod(-1,keepdims=True)
    assert 1<=e.min() and e.max()<2.2
    def solve(rhs,k=K):
        g=0
        for j in range(50):
            a=-pk(rhs+(e-1.6)*g,k)/1.6
            if rms(a-g)<1.e-14: return a
            g=a
        raise ArithmeticError('fixed point')
    I=np.eye(3)
    g,s,phi,A,B,G,S={},{},{},{},{},{},{}
    cs=np.empty((3,3),complex)
    for i in range(3):
        g[i]=solve(e*I[i])
        q=e*(I[i]+g[i])
        cs[i]=np.mean(q,axis=(0,1,2))
        s[i]=q-cs[i]
        phi[i]=it(-1j*dot(K,ft(g[i]))/lap)
        A[i]=it(1j*np.cross(K,ft(s[i]))/lap)
        assert rms(grad(phi[i],K)-g[i])<1.e-11
        assert rms(curl(A[i],K)-s[i])<1.e-11
        assert rms(pk(A[i],K))<1.e-11
    c=cs.trace().real/3
    assert norm(cs-c*I)<1.e-12
    for i in range(3):
        for j in range(3):
            t=(i,j)
            B[t]=e*phi[i]*I[j]-np.cross(I[j],A[i])
            G[t]=solve(B[t])
            S[t]=B[t]+e*G[t]
            assert norm(np.mean(S[t],axis=(0,1,2)))<1.e-13
            assert rms(pk(S[t],K))<1.e-12
    print('cell n, range, c, max unit corrector and second gradient',n,
          e.min(),e.max(),c,max(map(rms,g.values())),max(map(rms,G.values())))
    for N in (.5,2.,6.,50.,500.):
        u=np.array([1.,2.,-1.5])
        u=u/norm(u)*.8/max(1.,N)
        p=np.cross(u,np.array([1.,2j,1.]))
        p=p/norm(p)
        pq=K+u
        f=norm(u)/(2*pi*sqrt(c))
        z=2j*pi*f
        H=-np.cross(u,p)/(2*pi*f)
        F=np.exp(-.5*KK*N*N)
        def trunc(x):
            return it(F*ft(x))
        def psi(x):
            return it(-(1-F)*1j*dot(K,ft(x))/lap)
        def potential(x):
            return it((1-F)*1j*np.cross(K,ft(x))/lap)
        P=sum(phi[i]*p[i] for i in range(3))
        M=sum(A[i]*p[i] for i in range(3))
        V=sum(potential(A[i])*p[i] for i in range(3))
        W=trunc(M)-1j*np.cross(u,V)
        R=0
        rb=0
        for i,j in B:
            t=(i,j)
            y=1j*u[j]*p[i]
            Y=psi(G[t])
            Z=potential(S[t])
            P=P+y*Y
            M=M+y*Z
            W=W+y*Z
            R=R+y*(trunc(S[t])-e*trunc(G[t])+1j*(e*u*Y-np.cross(u,Z)))
            rb+=abs(y)*(rms(trunc(S[t]))+e.max()*rms(trunc(G[t]))+
                          norm(u)*(e.max()*rms(Y)+rms(Z)))
            assert rms(grad(Y,K)+trunc(G[t])-G[t])<2.e-12
            assert rms(curl(Z,K)+trunc(S[t])-S[t])<2.e-12
        E=p+grad(P,pq)
        D=c*p+curl(M,pq)
        assert rms(e*E-D-R)<2.e-12 and rms(R)<=rb+1.e-14
        assert rms(M-curl(V,pq)-W)<1.e-12
        # Inward use, electric solenoidal constraint on a twisted cell
        Eexact=p+solve(e*p,pq)
        assert rms(Eexact-E)<=rms(R)+1.e-12
        assert rms(pk(e*Eexact,pq))<1.e-12
        assert rms(e*Eexact-D)<=(1+e.max())*rms(R)+2.e-12
        # Outward use in the time evolution for both signs
        for h in (-1,1):
            zz=h*z
            Ea=E-zz**2*V
            Ha=h*H+zz*M
            first=zz*Ha+curl(Ea,pq)
            second=e*zz*Ea-curl(Ha,pq)
            assert rms(first-zz**2*W)<4.e-12
            assert rms(second-zz*R+e*zz**3*V)<4.e-12
            # Removing corrections recovers the homogeneous field
            assert rms(Ha-zz*M-h*H)<1.e-14
            assert rms(p-zz**2*V-Ea+grad(P,pq))<1.e-14
        print('N, f, flux error, bound, constraint repair, magnetic residual, electric residual',
              N,*(f'{v:.7g}' for v in (f,rms(R),rb,rms(Eexact-E),rms(first),rms(second))))

def check_budgets():
    # Dyadic cost from removing the random radius in (58).
    for p in [2,7,30,1.e2,1.e4,1.e7]:
        for c in (.03,.3,1):
            r=2.**np.arange(30)
            v=((2*r)**1.5*np.exp(-c*r**3/(2*p))).sum()
            assert v<20*sqrt(p/c)
            assert (r**.5*np.exp(-c*r**3/(2*p))).max()<2*(p/c)**(1/6)
    assert 4/3+.5+1/6<=2.
    for n in (1,2,100,5000):
        # derivative of heat kernel, then bound using a square-root gain
        assert 2+quad(lambda t:exp(.25*t),0,2*log(n))[0]<=4*np.sqrt(n)+1.e-5
    # The annulus graph and energy iteration, deliberately large constants
    nodes=[tuple(x) for x in np.ndindex(3,3,3) if tuple(x)!=(1,1,1)]
    dist={nodes[0]:0}
    for k in range(25):
        for a in list(dist):
            for b in nodes:
                if sum(abs(x-y) for x,y in zip(a,b))==1:dist.setdefault(b,k+1)
    assert len(dist)==26 and max(dist.values())<25
    assert 2+8*200<2000
    for M in (1.,1.2,3.,12.,50.,2500.):
        a=.5*np.log2(1+1/(2000*M))
        assert (6+3/a-3)*a>=3.
        assert abs(2**(-2*a)-2000*M/(1+2000*M))<1.e-15
    # Verify positive-cone slice measure by integrating over energy (change of variables).
    worst=0
    for c in (1.,2.,9.,25.):
        for t in (0.,.1,.55,.8164,1.,2.1):
            for d in (.005,.06,.2):
                # f=1, t is transverse momentum/sqrt(c); dominant sector.
                start=t*sqrt(1.5)
                lo=np.arctan((start-1)/d)
                def jac(x):
                    r=1+d*np.tan(x)
                    return 1. if t==0 else r/np.sqrt(r*r-t*t)
                v=d*sqrt(c)*quad(jac,lo,pi/2,epsabs=1.e-9)[0]
                ratio=v/(pi*d*sqrt(3*c))
                worst=max(worst,ratio)
                assert ratio<1+1.e-8
    # Local equipartition against a cutoff
    rng=np.random.default_rng(47)
    for f in [.001,.01,.02]:
        d=f**2.5*(1+log(1/f))**2
        for r in np.geomspace(1/f,1/d,31):
            h=rng.uniform(.01,2)
            b=d/f+h/(f*r)
            x=.5*b+sqrt((b/2)**2+h*h+h*d/f)
            assert x<3*(h+d/f)
    print('moment, heat, annulus, cone and balance checks passed; largest slice ratio',worst)

if __name__=='__main__':
    check_budgets()
    check_correctors()

