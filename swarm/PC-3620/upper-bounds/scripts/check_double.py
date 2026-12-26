#!/usr/bin/env python3
"""Coarse cells with one resonant line. Checks for 3D gap indices."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import pi
from check_rectangle import ck,eq,herm,adj,comm,norm1,norm2,stats
rng=np.random.default_rng(244016)
def unit(m,d=3):
    x=rng.normal(size=(m,d))
    return x/la.norm(x,axis=-1)[:,None]
def lattices():
    for k in range(12):
        a=np.eye(3)+rng.normal(size=(3,3))*.13
        a[:,0]*=rng.uniform(.3,1.5)
        v=abs(la.det(a))/(2*pi)**3
        labels=np.indices((11,11,11)).reshape(3,-1).T-5
        labels=labels[np.any(labels!=0,axis=1)]
        L=la.norm(labels@a.T,axis=-1).min()
        G=2*pi*la.inv(a).T
        q=labels@G.T
        t=la.norm(q,axis=1)
        ck('short reciprocal',L**2/(32*pi**2*v),t)
        for _ in range(5):
            i=int(rng.integers(len(q)))
            s=la.norm(np.cross(q,q[i]),axis=-1)
            ck('cross product gap',L/(2*pi*v),s[s>1.e-6])
            Q=1.+rng.uniform(18,40)
            mask=(t<=Q)&(t>=t[i])&(s>1.e-6)
            if not any(mask): continue
            sin=s[mask]/(t[mask]*t[i])
            ck('inverse sine sum',np.sum(1/sin),512*v*Q**3*(1+v/L**3))
            for z in [.001,.01,.05,.2,.8]:
                ck('thin cone count',sum(sin<z),100*v*Q*max(Q*z,1/L)**2)
        for Y in [1,2]:
            keep=t<=16*Y
            Q=q[keep];S=t[keep]
            w=Y**3/S**2
            sin=la.norm(np.cross(Q[:,None],Q[None,:]),axis=-1)/np.outer(S,S)
            bound=np.sum(np.outer(w,w)[sin>1.e-7]/sin[sin>1.e-7])
            ck('total pair weight',bound,2.**22*v**2*Y**8*(1+v/L**3))
    x=unit(50000)
    for _ in range(40):
        a,b=unit(2)
        w,z=rng.uniform(.03,.2,size=2)
        f=np.mean((abs(x@a)<w)&(abs(x@b)<z))
        ck('two spherical slabs',f,16*w*z/la.norm(np.cross(a,b)))
def dynamics():
    # Test the product comparison with noncommuting Hermitian matrices.
    for _ in range(70):
        n=6; ep=rng.uniform(.01,.45)
        D=np.diag(rng.uniform(-2.,2.,size=n))
        H=herm(n);F=herm(n)
        R=np.diag([0,0,0,1,1,1])
        H=H-R@H-H@R+2*R@H@R
        def prop(L,V,s):
            return la.expm(1j*(s+L)*D)@la.expm(-1j*L*(D-ep*V))@la.expm(-1j*s*D)
        h=rng.uniform(.01,3)
        Z=np.diag(D); delta=Z[:,None]-Z[None,:]
        ints=lambda s:h*F*np.exp(1j*(s+h/2)*delta)*np.sinc(.5*h*delta/pi)
        P1,P2=ints(0),ints(h)
        u1,u2=(prop(h,H,s) for s in [0,h])
        g1,g2=(prop(h,H+F,s) for s in [0,h])
        W1,W2=(la.expm(1j*ep*p) for p in (P1,P2))
        W=la.expm(1j*ep*(P1+P2))
        D0=norm1(g2@g1-W@u2@u1)
        e0=norm1(g2-W2@u2)+norm1(g1-W1@u1)
        ck('relative product recursion',D0,e0+norm1(comm(u2,W1))+ep**2/2*norm1(comm(P1,P2)))
        ck('linear comparison cost',norm1(comm(u2,W1)),ep*norm1(comm(u2,P1)))
        ck('line invariance',norm2(comm(u1,R)),1.e-12)
        d=norm2(g2@g1-u2@u1)**2
        ck('from first to squared costs',d,4*D0+2*ep**2*norm2(P1+P2)**2)
    for _ in range(20):
        n=500
        Y=rng.uniform(.0001,.05,size=n)
        s=1/Y*rng.uniform(2,1.e5,size=n)
        Q=(16*Y*s)**rng.random(n)/s
        R=(16*Y*s)**rng.random(n)/s
        ck('mixed commutator',np.sqrt(s/Q)/Y**1.5*np.minimum(1,s*R*Q),4*s/Y)
        ck('coarse edge',s/np.sqrt(Q*R)*np.minimum(Q,R)/Y,s/Y)
        z=s*Y**2>1
        if np.any(z):
            ck('long increment',s[z]**.75/Y[z]**1.5,s[z]/Y[z])
        if not np.all(z):
            ck('short increment',s[~z]**1.5,s[~z]/Y[~z])
def model():
    n=7000
    def dot(p,q):return (p*q).sum(axis=-1)
    def grad(p):return p/(1-dot(p,p))[:,None]**.5
    c=.76*unit(n,2)*np.sqrt(rng.random((n,1)))
    axis=unit(n,2); ortho=axis[:,::-1]*np.array([1,-1])
    Y=10.**rng.uniform(-10,-5,n)
    A=1-dot(c,c)
    b=ortho-(dot(axis,c)*dot(ortho,c)/(A+dot(axis,c)**2))[:,None]*axis
    b/=la.norm(b,axis=1)[:,None]
    q=Y[:,None]*rng.uniform(-2,2,size=(n,3))
    q[:,2]*=rng.uniform(.2,15,n)
    p=c+rng.uniform(-6,6,size=(n,2))*Y[:,None]
    Q=la.norm(q,axis=1)
    det=q[:,2]+dot(2*p+q[:,:2],q[:,:2])/(np.sqrt(1-dot(p,p))+np.sqrt(1-dot(p+q[:,:2],p+q[:,:2])))
    good=abs(dot(q[:,:2],c)+q[:,2]*np.sqrt(A))>2048*Y**3/Q
    good &= (Q<12*Y)
    ck('enlarged detuning',Y[good]**3/Q[good],abs(det[good]))
    Z=Y**1.12
    p=c+unit(n,2)*.5*Y[:,None]
    pp=-p+Z[:,None]*ortho+axis*Y[:,None]*.4
    deriv=dot(b,grad(pp)+grad(p))
    ck('common tilt slope',Z/32,deriv)
    # x-direction averaging on the narrow part leaves the y sum unchanged
    eq('fixed perpendicular sum',dot(pp+p+.02*Y[:,None]*axis,ortho),Z)
def balance():
    # Use base-2 exponents with base e=2^(-174*j)
    for j in [1,3,5]:
        a=56*j
        X=112*j;Y=111*j;h=113*j;r=118*j;e=174*j;v=438*j
        eq('large angles',X/2,a)
        eq('double bands',(4*Y-v)+X,e-a)
        eq('single bands',(4*X-v)/2+h,e-a)
        eq('small angles',r,e-a)
        eq('index',3*(e-a/2),v)
        for R in np.linspace(X,h,100):
            L=2*R-X
            ck('narrow angular piece',R-L/2,a)
            ck('wide angular piece',(Y+L-R)/2,a)
            ck('short endpoint comparison',Y*1.5-R,a)
            ck('large angle second cost',L-R,a)
            ck('quadratic variation small',L,2*Y)
            ck('adjusted horizon',2*e+(2*r+R-X)-(e+r)-(L-R),2*e)
            eq('second cost exponent',2*e+(2*r+R-X)-(e+r)-(L-R),e+r)
            ck('horizon through shifted time',2*r+R-X,2*e)
            for b0 in [0.,30.*j,120.*j,235.*j]:
                a0=min(2*r+R-X,b0)
                ck('all width pairs squared',e+r,2*e+a0-b0-(L-R))
        for scale in np.linspace(.1,50,50):
            ck('packing update',.5*scale,.5*(1+scale**1.5)**.5*max(1,scale**.25))
if __name__=='__main__':
    lattices();dynamics();model();balance()
    for name,(n,r) in stats.items(): print(f'{name:32} n={n:7d} max ratio={r:.8g}')
