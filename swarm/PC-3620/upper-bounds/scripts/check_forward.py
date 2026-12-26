#!/usr/bin/env python3
"""Small numerical checks for the one-way spectral estimate, not proof.
Run from the workspace root with python3 submission/scripts/check_forward.py.
"""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
import itertools
from math import pi, sqrt, exp
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
rng=np.random.default_rng(675430)
R=sqrt(.75)
B_area=pi*R*R
counts={}
def chk(label,lhs,rhs,eps=1e-9):
    assert lhs<=rhs+eps*(1+abs(rhs)),(label,lhs,rhs)
    cnt,mx=counts.get(label,(0,0.0))
    counts[label]=(cnt+1,max(mx,lhs/rhs if rhs>1e-14 else 0.0))
def close(label,lhs,rhs,tol=2e-11):
    err=la.norm(lhs-rhs)/max(1.0,la.norm(rhs))
    chk(label,err,tol)

def F(x,a):
    return a*a/(a*a+x*x)

def cutoff(x,vec=False):
    p=x[...,:2]
    z=x[...,2]
    chi=np.maximum(0.,1-np.sum(p*p,axis=-1)/(.75))
    h=np.clip(np.minimum(2*z,3-2*z),0.,1.)
    w=chi*h
    if not vec:
        return w[...,None]
    b=np.array([1.,0.,0.])-x[...,:1]*x/np.maximum(np.sum(x*x,axis=-1,keepdims=True),1e-20)
    return w[...,None]*b

def point_checks():
    n=120000
    for dx in [1e-5,.025,.3,1.3]:
        x=rng.normal(size=(n,3))*.65+[0.,0.,.75]
        y=x+rng.normal(size=(n,3))*dx
        z=x.copy()
        z[:,2]+=dx
        for v in (False,True):
            jump=la.norm(cutoff(x,v)-cutoff(y,v),axis=1)
            chk('m diameter and Lipschitz',(jump/np.minimum(1.,6*la.norm(x-y,axis=1))).max(),1)
            chk('m axial Lipschitz',la.norm(cutoff(x,v)-cutoff(z,v),axis=1).max(),4*dx)
    for d in [.01,.001,.00001]:
        x=rng.normal(size=(n,3))
        x/=la.norm(x,axis=1)[:,None]
        x*=1+d*rng.normal(size=(n,1))*1.5
        y=x.copy()
        y[:,2]+=rng.uniform(-d/2,d/2,size=n)
        chk('shift of free weight',np.sqrt(F(np.sum(y*y,axis=1)-1,2*d)/F(np.sum(x*x,axis=1)-1,2*d)).max(),exp(.255))
        z=rng.uniform(-2,2,n)
        D=rng.uniform(.5,1,n)
        chk('linear vs radial F',np.max(np.where(abs(z-D)<=.25,F(z-D,1.5*d)/F(z*z-D*D,2.25*1.5*d),0)),1)
        chk('outside axial tail',2*1.5*d*np.arctan(1.5*d/.25),8*(1.5*d)**2)
        chk('filtered axial remainder',np.max(abs(z-D)*np.sqrt(F(z*z-D*D,2*d))*np.clip(np.minimum(2*z,3-2*z),0,1)),4*d)
    for vec in [False,True]:
        # on-shell average over the disk. azimuthal average is explicit
        val=quad(lambda r: (1-r*r/.75)**2*(1-.5*r*r*vec)/(2*sqrt(1-r*r))*2*r/.75,0,R)[0]
        chk('on-shell beam mass',1/6,val)
        print('disk average |J|^2 at L0=0, vector =',vec,':',round(val,8))

def shell_integral(q,a,b):
    # squared radius = 1 + a*tan(u); perform the angular integral exactly
    def f(u):
        r=sqrt(max(0.,1+a*np.tan(u)))
        return pi*a*b/(2*q)*(np.arctan(((r+q)**2-1)/b)-np.arctan(((r-q)**2-1)/b))
    lo=-np.arctan(1/a)
    breaks=sorted(set([lo,0.,pi/2]+[np.arctan(((1+k*q)**2-1)/a) for k in [-1,1]]))
    return sum(quad(f,l,h,epsabs=1e-14,limit=300)[0] for l,h in zip(breaks,breaks[1:]))
def shell_checks():
    for d in [.01,.003,.001]:
        a=2.25*1.5*d
        b=2*d
        for q in [.0001,.025,.1,1/6,.25,.95,1.9,2.,2.025,4]:
            val=shell_integral(q,a,b)
            chk('3D sphere overlap',val,pi**3*a*b/(2*q))
            chk('weighted overlap with tail',val*min(1.,6*q)**2+8*(1.5*d)**2*B_area,671*d*d)
    # Direct polar integration for two modest cases
    for q in [.5,2.]:
        a=.12
        b=.19
        def polar(r):
            val=quad(lambda x:F(r*r+q*q-1+2*r*q*x,b),-1,1,epsabs=1e-11)[0]
            return 2*pi*val*r*r*F(r*r-1,a)
        val=quad(polar,0,np.inf,epsabs=1e-10)[0]
        close('quadrature cross-check',np.array(val),np.array(shell_integral(q,a,b)),1e-8)
    c=(2.25*1.5*pi**3*6+8*1.5**2*B_area)
    c1=exp(.255)*sqrt(2*671/B_area)
    c2=sqrt(2)*(31+12*.1)/(1/sqrt(6)-.04)
    chk('coefficient shell',c,671)
    chk('coefficient shift',c1,31)
    chk('coefficient gap',c2,125)
    chk('coefficient scalar',250/.99,256)
    chk('coefficient Maxwell',250/2**1.5,90)
    print('constants',*[f'{x:.6f}' for x in [c,c1,c2,250/.99,250/2**1.5]])

def media():
    # exact compressions of a real trigonometric polynomial, by convolution
    indices=np.array(list(itertools.product(range(-1,2),repeat=3)))
    for i in range(24):
        rec=np.diag([.31,.43,.85])+rng.normal(scale=.09,size=(3,3))
        k=rng.normal(scale=.14,size=3)+np.array([0,0,.15])
        if i%4==0:
            # slow stripes and a mode close to back-scattering
            rec=np.array([[.062,.012,0],[0,.17,0],[.001,.001,1.]])
            k=np.array([.01,.02,0.])
        modes=np.array([[1,0,0],[0,1,0],[1,-1,0],[0,0,1],[0,0,2]])
        coeff=rng.normal(size=5)+1j*rng.normal(size=5)
        coeff*=.45/np.sum(abs(coeff))
        V=.1*np.eye(len(indices),dtype=complex)
        diff=indices[:,None,:]-indices[None,:,:]
        for m,c in zip(modes,coeff):
            P=np.all(diff==m,axis=-1)
            V+=P*c+P.T*c.conjugate()
        chk('potential contraction',la.norm(V,2),1)
        yield k+indices@rec,V

def matrix_checks():
    for j,(x,V) in enumerate(media()):
        d=[.006,.02,.08][j%3]
        n=len(V)
        z=x[:,2]
        r2=(x*x).sum(axis=1)
        I=np.eye(n)
        pick=np.flatnonzero((x[:,:2]**2).sum(axis=1)<.75)
        D=np.sqrt(1-(x[pick,:2]**2).sum(axis=1))
        g=1/np.sqrt(2*D)
        G=I[:,pick]*g
        L0=np.diag(z[pick]-D)
        L=L0-d*G.T@V@G
        eig,U=la.eigh(L)
        # integrate the compressed pencil over a continuous axial shift.
        t=d/8
        shifts=np.array([-.3*d,.12*d,d])
        for sh in shifts:
            close('L exact shift',np.sort(eig+sh),la.eigvalsh(L+sh*np.eye(len(D))))
        cuts=np.sort(np.r_[-t-eig,t-eig])
        m=(cuts[:-1]+cuts[1:])/2
        exact=(np.diff(cuts)@(np.abs(m[:,None]+eig[None,:])<t))
        close('trace density by direct integration',np.abs(U)**2@exact,np.ones(len(D))*2*t)
        for sh in [-eig[len(eig)//2],-eig[0],.01]:
            U0=U[:,abs(eig+sh)<t+.5*d]
            P=U0@U0.conj().T
            f=F(np.diag(L0)+sh,1.625*d)
            chk('projector <= 2 F',la.eigvalsh(P/np.sqrt(f[:,None]*f[None,:]))[-1],2.)
        for vec in [False,True]:
            nc=3 if vec else 1
            m=cutoff(x,vec)
            M=(m[:, :,None]*I[:,None,:]).reshape(n*nc,n)
            J=M@G
            W=np.kron(V,np.eye(nc))
            if vec:
                def curl(a):
                    i,h,l=a
                    return 1j*np.array([[0,-l,h],[l,0,-i],[-h,i,0]])
                C=la.block_diag(*map(curl,x))
            else:
                C=np.diag(np.sqrt(r2))
            H0=C@C-np.eye(n*nc)
            H=H0-d*W
            day=np.zeros(n)
            day[pick]=D
            A=np.repeat(z+day,nc)[:,None]*J
            rem=(np.repeat(z-day,nc)[:,None]*J)@G.T@V@G
            K=(M@V-W@M)@G
            close('exact intertwiner HJ',H@J,A@L+d*(K+rem))
            eig0,T=la.eigh(H0)
            filt=(T*np.sqrt(F(eig0,2*d)))@T.conj().T
            chk('filtered axial matrix',la.norm(filt@rem,2),4*d)
            chk('Maxwell gradient or scalar',la.norm(filt@K,2),la.norm(np.repeat(np.sqrt(F(r2-1,2*d)),nc)[:,None]*K,2)+4*d)
            # Check transfer after the shift by averaging over the whole
            # axial parameter of this finite pencil, avoiding box effects.
            if j<8:
                shift_integral_check(x,V,eig,U,G,vec,d,t,pick)
            gap=min(abs(la.eigvalsh(H)))
            if gap>1e-10:
                chk('preconditioned inverse',la.norm(la.inv(H)@(T/np.sqrt(F(eig0,2*d))),2)*min(gap,d),sqrt(2))
            mass=np.eye(n*nc)+d*W
            val,S=la.eigh(mass)
            Rinv=(S/np.sqrt(val))@S.conj().T
            # At a fixed centre, check the spectral distance comparison.
            gs=min(abs(la.eigvalsh(Rinv@C@C@Rinv)-1))
            chk('mass gap reduction',gs*(1-d),gap)
            if vec:
                same=la.eigvalsh(C@la.inv(mass)@C)
                close('Maxwell nonzero spectra',np.sort(same),la.eigvalsh(Rinv@C@C@Rinv))

def shift_integral_check(x,V,eig,U,G,vec,d,t,pick):
    def calc(z):
        y=x.copy()
        y[:,2]+=z
        m=cutoff(y,vec)
        h=F(np.sum(y*y,axis=1)-1,2*d)
        K=(m[:,None,:]-m[None,pick,:])*V[:,pick,None]*G[pick,np.arange(len(pick))][None,:,None]
        T=np.sqrt(h)[:,None,None]*K
        return np.sum(abs(np.einsum('ijk,jl->ilk',T,U))**2,axis=(0,2))
    # individual intervals per eigenvalue, no sampling of a hard window
    def total(half):
        zz,ww=np.polynomial.legendre.leggauss(16)
        return half*sum(sum(w*calc(-l+half*z)[i] for z,w in zip(zz,ww)) for i,l in enumerate(eig))
    x1,x2=total(t),total(t+.5*d)
    chk('averaged transfer finite pencil',sqrt(x1),exp(.255)*sqrt(2*t/d*x2)+4*d*sqrt(2*t*len(eig)))

if __name__=='__main__':
    point_checks()
    shell_checks()
    matrix_checks()
    for label,(cnt,mx) in sorted(counts.items()):
        print(f'{label:42s} tests {cnt:4d}, max lhs/rhs {mx:11.7f}')
    print('PASS')
