#!/usr/bin/env python3
"""Numerical tests of transverse transfer and of averaging across two opposite cells.
All integrations and examples here are diagnostics, not proof.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(900345)
records={}
def check(label,a,b,atol=1e-12):
    assert a<=b+atol*(1+abs(b)),(label,a,b)
    n,r=records.get(label,(0,0))
    records[label]=(n+1,max(r,a/b if b>0 else 0))
def equal(label,a,b,eps=1e-10):
    check(label,la.norm(a-b),eps*max(1,la.norm(b)),atol=1e-14)
def adj(A):
    return A.conjugate().T
def zmat(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def contraction(n):
    v=zmat(n,n)
    v=(v+adj(v))*.5
    return v/la.norm(v,2)
def d(p):
    return np.sqrt(1-p*p)
def g(p):
    return 1/np.sqrt(2*d(p))
def oblong_overlap(x,a,b):
    return np.maximum(0,np.minimum(a-x,b)-np.maximum(-a-x,-b))
def phase_checks(A,B,X,a,b):
    """Average projected pairs over all common scalar shifts."""
    u,U=la.eigh(A)
    v,V=la.eigh(B)
    m,n=X.shape
    Y=adj(U)@X@V
    D=np.kron(A,np.eye(n))-np.kron(np.eye(m),B.T)
    w,T=la.eigh(D)
    weights=abs(adj(T)@X.ravel())**2
    test=np.dot(weights,oblong_overlap(w,a,b))
    # independent count by integrating the piecewise constant projections
    stops=np.sort(np.r_[-u-a,-u+a,-v-b,-v+b])
    exact=0.
    trace1=0.
    trace2=0.
    for l,h in zip(stops[:-1],stops[1:]):
        s=(l+h)*.5
        P=U[:,abs(u+s)<=a]
        Q=V[:,abs(v+s)<=b]
        W=adj(P)@X@Q
        exact+=(h-l)*la.norm(W)**2
        trace1+=(h-l)*np.sum(la.svdvals(W))
        trace2+=(h-l)*la.norm(X@Q)**2
    equal('two spectral windows via difference operator',test,exact)
    equal('one-window trace',trace2,2*b*la.norm(X)**2)
    check('geometric trace norm transfer',trace1,2*np.sqrt(a*b)*np.sum(la.svdvals(X)))
    check('min-width transfer',exact,2*min(a,b)*np.sum(weights[abs(w)<=a+b+1e-13]))
    check('HS transfer',exact,2*min(a,b)*la.norm(X)**2)
    for u0 in [.02,13.7]:
        equal('interaction group vs kernel generator',la.expm(1j*D*u0)@X.ravel(),
              (la.expm(1j*u0*A)@X@la.expm(-1j*u0*B)).ravel())
    # Block restriction of a short average. Check triangle norm bounds in both ideals.
    P=U[:,abs(u)<=a]
    Q=V[:,abs(v)<=b]
    if P.shape[1] and Q.shape[1]:
        f=adj(P)@X@Q
        h=1/(4*max(a,b))
        energy=u[abs(u)<=a,None]-v[None,abs(v)<=b]
        ave=f*np.sinc(h*energy/(2*pi))*np.exp(.5j*h*energy)
        for lab,fn in [('HS',la.norm),('trace',lambda W:sum(la.svdvals(W)))]:
            check('short average perturbation '+lab,fn(f-ave),.5*fn(f))
            check('short average inverse '+lab,fn(f),2*fn(ave))

def contour_cases():
    for i in range(28):
        r=[1/1024,1/512,1/256][i%3]
        p0=(.18+.14*rng.random())*(-1)**i
        p1=(.16+.14*rng.random())*(-1)**i
        if i%4==1:
            p1=p0*(-1)+np.sign(p0)*70*r
        phi=abs(p0+p1)
        sign=np.sign(p0+p1)
        assert phi>=64*r
        m,n=3,4
        p=p0+(rng.random(m)-.5)*r
        q=p1+(rng.random(n)-.5)*r
        delta=.4*r**1.5
        V,W=contraction(m),contraction(n)
        a=r*r*(1+i%3)
        b=r*r*2.5
        s=a+b
        sigma=1 if i%5<3 else -1
        # Center some collisions at h=0, others away
        u=sigma*d(p)+rng.normal(scale=2*delta,size=m)
        v=-sigma*d(q)+rng.normal(scale=2*delta,size=n)
        u[0]=sigma*d(p[0])
        v[0]=-sigma*d(q[0])
        X0=zmat(m,n)
        mass=la.norm(X0)**2
        def matrices(h):
            gp,gq=g(p+h),g(q+h)
            A=np.diag(u-sigma*d(p+h))-sigma*delta*gp[:,None]*V*gp[None,:]
            B=np.diag(v+sigma*d(q+h))+sigma*delta*gq[:,None]*W*gq[None,:]
            X=gp[:,None]*X0*gq[None,:]
            return A,B,X
        def D(h):
            A,B,X=matrices(h)
            return sigma*sign*(np.kron(A,np.eye(n))-np.kron(np.eye(m),B.T)),X.ravel()
        phase_checks(*matrices(0.),a,b)
        L=0.
        # use a mesh fine enough to resolve the narrow spectral window
        hh,ww=np.polynomial.legendre.leggauss(220)
        for h,w in zip(r*hh/2,ww/2):
            M,x=D(h)
            lam,T=la.eigh(M)
            weight=abs(adj(T)@x)**2
            val=np.sum(weight[abs(lam)<=s])
            L+=w*val
            check('spectral indicator vs resolvent',val,2*s*s*np.dot(weight,1/(lam**2+s**2)))
        check('opposite shifts (numerical integral)',L,32*pi/3*s/(r*phi)*mass)
        # holomorphic extension and pointwise circular contour bound
        arc_sum=0.
        for ang in np.arange(.01,pi,.09):
            h=r*np.exp(1j*ang)
            M,x=D(h)
            _,y=D(h.conjugate())
            check('continued kernel size',max(la.norm(x)**2,la.norm(y)**2),mass)
            check('imaginary part on contour',phi*h.imag/2,la.eigvalsh((M-adj(M))/(2j))[0])
            res=la.inv(M+1j*s*np.eye(m*n))
            check('resolvent contraction',la.norm(res,2)*(s+phi*h.imag/2),1)
            f=np.vdot(y,res@x)*(1-(h/r)**2)
            check('weighted arc integrand',abs(f)*r,4*mass/phi)
            arc_sum+=abs(f)*r*.09
        check('integrated arc',arc_sum,4.1*pi*mass/phi)
    for i in range(25):
        n=5
        phase_checks(contraction(n),contraction(n+2),zmat(n,n+2),.55,.72)
def covering():
    for r in [1/128,1/512,1/2048]:
        # q_y-displacement and exact kernel support length for each pair
        N=int(.3/r)
        mid=np.arange(-N,N)*r+r/2
        for u in np.linspace(-.75,.75,25):
            near,far=0.,0.
            for h in [int(np.floor(u/r)),int(np.floor(u/r))+1]:
                length=max(0.,r-abs(u-h*r))
                if length==0 or abs(h)>=2*N: continue
                phi=np.abs(mid[max(0,h):min(2*N,2*N+h)]+mid[max(0,-h):min(2*N,2*N-h)])
                near+=length*np.sum(phi<64*r)
                far+=length*np.sum(1/phi[phi>=64*r])
            check('tangent angular mass',near,65*r)
            check('complement angular integral',far,2*np.log(2/r))
if __name__=='__main__':
    contour_cases()
    covering()
    print('For equality checks the denominator is the error tolerance.')
    for k,(n,v) in sorted(records.items()):
        print(f'{k:49s} {n:6d} max ratio {v:.8g}')
    print('PASS')
