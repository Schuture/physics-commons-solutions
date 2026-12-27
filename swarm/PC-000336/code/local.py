#!/usr/bin/env python3
"""Equation, shell and norm checks for localization.md and twist.md.
Tests only. Periodic homogeneous Fourier computations and artificial matrices.
"""
from itertools import product
from math import pi, sqrt
import numpy as np
from scipy.linalg import block_diag, eigh, eigvalsh, norm

def cross(k):
    return np.cross(k[...,None,:],np.eye(3)).swapaxes(-1,-2)
def symbols(k):
    c=cross(k)
    o=np.zeros_like(c)
    return np.concatenate([np.concatenate([o,-c],axis=-1),
                            np.concatenate([c,o],axis=-1)],axis=-2)
def finite():
    """Hermitian Fourier matrices keep an exact curl kernel."""
    rng=np.random.default_rng(730)
    G=np.array(list(product(range(-1,2),repeat=3)))
    L=len(G)
    u=np.exp(2j*pi*G@G.T/3)/sqrt(L)
    U=np.kron(u,np.eye(6))
    # local energy cells in order H,E
    s=1+.8*rng.random(L)
    V=rng.uniform(.3,2.,L)*(rng.uniform(size=L)<.35)
    tt=.6+.2*rng.random(L)
    r=np.repeat(np.arange(L),6)
    hyp=np.arange(6*L)%6>=3
    def W(t):
        return np.where(hyp,(s+V*t)[r],1.)
    ww=W(tt)
    star=W(0.)
    # V acting on the electric component
    inc=np.where(hyp,V[r],0.)
    for twist in (np.zeros(3),np.full(3,.21),np.array([.11,.2,.3])):
        A=symbols((G+twist)/3)
        D=U@block_diag(*A)@U.conj().T
        assert norm(D-D.conj().T)<1.e-12
        vacuum=la0=eigvalsh(D)
        L0=eigvalsh(D,np.diag(star))
        idx=vacuum>1.e-8
        # Multiplicities at zero, material comparison by rank
        assert np.sum(~idx)==L0.size-(2*L if any(twist) else 2*(L-1))
        assert np.sum(abs(L0)<1.e-8)==(2*L if any(twist) else 2*L+4)
        # Start with scalar Q distortions, randomized but within d/(4F)
        # First choose d using the undistorted torus
        f0=eigvalsh(D,np.diag(ww))
        j=np.argmax(np.minimum(np.min(abs(f0[:,None]-L0),axis=1),np.maximum(f0,0)))
        d=min(np.min(abs(f0[j]-L0))/8,f0[j]/10,1./16)
        F=2.
        geom=1+rng.uniform(-1,1,L)[r]*d/(4*F)
        w=ww*geom
        f,X=eigh(D,np.diag(w))
        assert np.sum(abs(f)<1.e-8)==np.sum(abs(L0)<1.e-8)
        assert min(f[idx]-vacuum[idx]/8)>0
        assert max(abs(f[idx]-f0[idx]))<d/2
        assert min(abs(L0-f[j]))>4*d
        psi=X[:,j]
        assert norm((w-star)/np.sqrt(star)*psi)*f[j]>=2*d*norm(psi*np.sqrt(star))
        assert norm(inc/np.sqrt(star)*psi)>=d/F*norm(psi*np.sqrt(star))
        response=f[j]*np.real(np.vdot(psi,inc*geom*psi))
        assert response>=d**3/(1024*F**2)
        h=1.e-5
        diff=(eigvalsh(D,np.diag(W(tt-h)*geom))[j]-
              eigvalsh(D,np.diag(W(tt+h)*geom))[j])/(2*h)
        assert abs(diff-response)<1.e-7
        x=X[:,idx]
        assert norm(x.conj().T@(w[:,None]*x)-np.eye(sum(idx)))<1.e-11
        # Bessel bounds for each low test, as in (18); include a cutoff
        phi=np.maximum(0,1-.4*np.sum(G[r]**2,axis=1))
        M=U.conj().T@(phi[:,None]*x)
        N=U.conj().T@((phi*w)[:,None]*x)
        assert np.max(np.sum(abs(M)**2,axis=1))<=2+1.e-13
        assert np.max(np.sum(abs(N)**2,axis=1))<=32+1.e-13
        assert abs(np.sum(M.conj()*N).real-norm(np.sqrt(w)[:,None]*phi[:,None]*x)**2)<1.e-11
        # Transverse-longitudinal high-mode estimate for products
        k=(G+twist)/3
        for K in (.25,.5,.65):
            keep=norm(k,axis=-1)>K
            y=M.reshape(L,2,3,-1)[keep]
            z=N.reshape(L,2,3,-1)[keep]
            c=np.einsum('ijk,ilkn->iljn',cross(k[keep]),y)
            div=np.einsum('ij,iljn->iln',k[keep],z)
            pair=abs(np.vdot(y,z))
            est=(norm(c)*norm(z)+norm(div)*norm(y))/K
            assert pair<est+1.e-12
        # Crossing identity in a random gauge direction
        alpha=rng.normal(size=len(w))
        A=U@block_diag(*symbols(np.tile([0,1/3,0],(L,1))))@U.conj().T
        cut=A+1j*(alpha[:,None]-alpha[None,:])*D
        assert abs(np.vdot(psi,(A-cut)@psi))<1.e-12
        derivative=(eigvalsh(D+h*A,np.diag(w))[j]-
                    eigvalsh(D-h*A,np.diag(w))[j])/(2*h)
        assert abs(np.vdot(psi,A@psi)-derivative)<1.e-6
        print('twist, d, nullity, mark and twist derivative errors',
              twist,d,np.sum(abs(f)<1.e-8),abs(diff-response),
              abs(np.vdot(psi,A@psi)-derivative))

def cutoff():
    """Nonperiodic carrier inside a torus. The separable cutoff on [-1.5,1.5]
    equals 1 on [-.5,.5], linear on the two remaining intervals. Its transform
    is the product of those of intervals of lengths 2 and 1.
    """
    for k in (np.array([.37,.13,-.215]),np.array([.096,.23,.119])):
        f=norm(k)
        E=np.cross(k,[1.,0.,0.])
        E=E/norm(E)/sqrt(2)
        H=-np.cross(k,E)/f
        Y=np.r_[H,E]
        assert norm(symbols(k)@Y-f*Y)<1.e-13
        # exact residual norm squared = 1/(4 pi²) integral of
        # |grad phi cross p|²+|grad phi cross H|². Grad covariance scalar.
        width=5/3
        scale=2*width**2
        exact=2*scale/(2*pi)**2
        assert exact<26 # shell norm squared
        last=0
        for m in (3,6,12):
            p=np.array(list(product(range(-m,m+1),repeat=3)))/3
            t=2*np.sinc(2*(p-k))*np.sinc(p-k)/sqrt(3)
            val=np.prod(t,axis=1)
            v=val[:,None]*Y
            D=symbols(p)-f*np.eye(6)
            h=np.einsum('mij,mj->mi',D,v)
            residual=norm(h)**2
            assert last<residual<exact+1.e-12
            assert residual>exact*(1-1./m)
            assert abs(norm(v)**2-width**3)<1./m**2
            last=residual
            u=np.linalg.solve(D,h[:,:,None])[:,:,0]
            assert norm(u-v)<1.e-11
            # The actual source on the shell is [T,phi] carrier.
            # The recovery gives the cell field of norm 1.
            assert norm(v)**2<=residual/(min(abs(norm(p,axis=-1)-f))**2)
        print('carrier frequency, last partial residual square, exact, shell norm square',
              f,last,exact,26)
    # All components of a moving twist derivative can be shifted to one layer.
    for P in (26,31,51):
        a=np.linspace(0,1,P,endpoint=False)
        sh=np.zeros(P);sh[P//2]=1
        grad=sh-1./P
        primitive=np.r_[0,np.cumsum(grad)[:-1]]
        assert norm(np.roll(primitive,-1)-primitive-grad)<1.e-14
        assert P//2>=P/3
    for z in ([0,0,1.],[.45,.4,.6],[.125,.125,.125]):
        # (13) exponential conjugation uses gradient norm <=1
        assert norm(symbols(np.array(z)),2)/(2*pi)<=.5/pi+1.e-15

def shells():
    """Worst-case spoiled radii and algebra of (16),(19)."""
    rng=np.random.default_rng(730)
    high=0
    for el in (1,3,7,20,50):
        for _ in range(1000):
            # including 2.1*el in the group variant.
            center=el*rng.uniform(0,350,3)
            good=np.arange(5,21,5)*el
            assert max(np.min(abs(good[:,None]-center),axis=1))>2.1*el
            r=el*np.arange(400)
            hit=(center-2.1*el<=r[:,None])&(r[:,None]<center+(21+2.1)*el)
            high=max(high,np.sum(np.any(hit,axis=1)))
            assert max(hit.sum(axis=0))<=26
    # Clipped cdf telescoping along monotone coordinates
    x=(np.arange(10000)+.5)/10000
    for r in (.07,.125,.2):
        ok=x<1-r
        for _ in range(100):
            a,b=sorted(rng.uniform(-.3,1.5,2))
            level=lambda u: np.clip(1/(.01+u),a,b)
            wt=rng.random(len(x))*2
            assert ((level(x)-level(x+r))*wt*ok).mean()<=2*r*(b-a)+1.e-12
    ratios=[]
    for _ in range(40):
        # (19) artificial split of eigenfields at the tested two cells.
        L=3;nc=(3*L)**3
        size=72
        Q=rng.random((size,2+2*nc))
        Q/=norm(Q,axis=0)
        select=rng.integers(0,2,size)
        eps=.0003
        for j in [0,1]:
            z=select==j
            Q[z,j]=eps*norm(Q[z,2+j*nc:2+(j+1)*nc],axis=1)
        ratios.append(Q[:,0]@Q[:,1]/(2*eps*sqrt(nc)))
        assert ratios[-1]<=1.
    # (18) numerical margin for all F represented
    for F in [1.,1.89,17.,2.e6]:
        K=np.ceil(1.e5*F)
        assert 48+100*F/K*27*100<100
    print('maximum spoiled radii total, maximum two-center norm ratio',high,max(ratios))
if __name__=='__main__':
    finite()
    cutoff()
    shells()
