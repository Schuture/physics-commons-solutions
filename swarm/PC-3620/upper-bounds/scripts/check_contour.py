#!/usr/bin/env python3
"""Combined translated dispersion, frame, kernel and moving source test, R19-R21."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(90111)
stats={}
def check(name,x,y):
    h=float(np.max(np.asarray(x)/y))
    assert np.isfinite(h) and h<=1+1e-7,(name,h)
    n,t=stats.get(name,(0,0.))
    stats[name]=(n+np.size(x),max(h,t))
def close(name,x,y,eps=1.e-9):
    check(name,la.norm(x-y),eps*max(1.,la.norm(y)))
def clip(w):
    z=np.mod(w+4,8)-4
    t=np.clip(abs(z)-2,0.,1.)
    return z*(1-10*t**3+15*t**4-6*t**5)
def dispersion(p):
    return np.sqrt(1-p@p)
def window(w):
    return 0. if max(abs(w))>=1 else np.prod(np.cos(np.pi*w/2))
def frame(p,sigma,k):
    d=dispersion(p)
    if k==1:return np.array([[1/np.sqrt(2*d)]])
    return np.vstack([np.eye(2)-np.outer(p,p)/(1+d),-sigma*p])/np.sqrt(2*d)
def psi(r):
    u=np.clip(r-1.,0.,1.)
    return 1.-3.*u*u+2.*u**3
def pair(n,sigma,rho,k):
    N=4
    phi=rng.uniform(.25,.55)
    h=2.**-24*phi
    # The relative perturbation is scaled to give visible interactions near resonance.
    # It is much larger than what the proof needs for the derivative inequality.
    e=3.*phi*h
    alpha=rng.uniform(-.28,.28,n)
    v=rng.normal(size=n);v/=la.norm(v)
    gamma=sigma*rho*(alpha-.75*phi*v)
    if la.norm(gamma)>.73:
        gamma=sigma*rho*(alpha+.75*phi*v)
    v=sigma*alpha/dispersion(alpha)-rho*gamma/dispersion(gamma)
    v/=la.norm(v)
    r0=np.zeros(n) if n==1 else np.array([-v[1],v[0]])*.28
    w1=rng.uniform(-.8,.8,(N,n))
    w2=rng.uniform(-.8,.8,(N,n))
    w1[-2:]+=np.array([81,240000000000.])[:,None]
    w2[-2:]+=np.array([-69,-180000000000.])[:,None]
    free=rng.uniform(-.35,.35,2*N);free[[N-1,2*N-1]]=[83.,-102.]
    W=rng.normal(size=(2*N,2*N))+1j*rng.normal(size=(2*N,2*N))
    W=W+W.conj().T;W/=la.norm(W,2)
    # Momentum values translated with the clipping windows. Diagonal offsets
    # include the fixed affine and axial terms and are specified at shift zero.
    def side(a,w,S,p,z):
        q=a+h*(r0+clip(w))
        d=np.array([dispersion(x) for x in q])
        qnew=q+h*z*v
        dm=np.array([dispersion(x) for x in qnew])
        # Stable evaluation of the small difference.
        diff=-z*(2*q@v+h*z)/(d+dm)
        f=free[p:p+N]-S*diff/phi
        deriv=S*((qnew@v)/dm)/phi
        M=la.block_diag(*(frame(x,S,k) for x in qnew))
        u=M.shape[0]//N
        L=np.diag(f.repeat(k))-S*(e/(phi*h))*(M.T@np.kron(W[p:p+N,p:p+N],np.eye(u))@M)
        return L,M,deriv
    def model(z,src=False):
        A,a,ap=side(alpha,w1,sigma,0,z)
        B,b,bp=side(gamma,w2,rho,N,z)
        G=np.kron(np.eye(N*k),A)-np.kron(B.T,np.eye(N*k))
        check("free translated derivative",1./3.,np.min(np.real(ap[:,None]-bp)))
        if not src:return G
        assert np.isreal(z)
        entries=np.zeros((N,N),complex)
        for i,p in enumerate(w1):
            for j,q in enumerate(w2):
                shift=h*(r0+z*v)
                rad=la.norm((alpha+h*p+shift)-sigma*rho*(gamma+h*q+shift))/phi
                entries[i,j]=window(p)*window(q)*W[i,j+N]*(psi(rad)-psi(2*rad))
        X=a.T@np.kron(entries,np.eye(a.shape[0]//N))@b
        return G,X.reshape(-1,order="F")
    for a,w in [(alpha,w1),(gamma,w2)]:
        p=a+h*(w+r0);q=a+h*(clip(w)+r0)
        for z in [-1.5,.5,1.9]:
            center=a+h*(r0+z*v)
            shifted=p+z*h*v
            q2=center+h*clip((shifted-center)/h)
            close("translated clipped points",q2,q+z*h*v,1.e-11)
            close("fixed affine term",(shifted-q2)@a,(p-q)@a,1.e-11)
    G,X0=model(0.,True)
    close("real self-adjointness",G,G.conj().T)
    I=np.eye(G.shape[0])
    S=2.0
    nodes,weights=leggauss(160)
    def resol(z):
        R=model(z)
        if z.imag>0:
            mn=la.eigvalsh((R-R.conj().T)/(2j))[0]
            check("lower imaginary bound",z.imag/8,mn)
        vec=la.solve(R+1j*I/S,X0)
        check("resolvent inequality",la.norm(vec)*(1/S+z.imag/8),la.norm(X0))
        return np.vdot(X0,vec)*(1-z**2/4)
    diameter=sum(2*w*resol(2*x) for x,w in zip(nodes,weights))
    z=2*np.exp(1j*np.pi*(nodes+1)/2)
    arc=sum(np.pi/2*w*1j*y*resol(y) for y,w in zip(z,weights))
    close("diameter plus arc",diameter,-arc,5.e-9)
    check("arc cost",abs(arc),16*np.pi*la.norm(X0)**2)
    total0=total=dercost=0.
    mu=np.sum(abs(W[:2,N:N+2])**2)
    for x,w in zip(nodes,weights):
        G,X=model(x,True)
        u,T=la.eigh(G)
        time=S*np.sinc(S*u/(2*np.pi))
        total+=w*la.norm(time*(T.conj().T@X))**2
        eps=.001
        dX=(model(x+eps,True)[1]-model(x-eps,True)[1])/(2*eps)
        check("moving source derivative",la.norm(dX),2**12*h*np.sqrt(mu)/phi)
        dercost+=w*la.norm(dX)**2
        check("moving source norm",la.norm(X),32*np.sqrt(mu))
        total0+=w*la.norm(S*np.sinc(S*u/(2*np.pi))*(T.conj().T@X0))**2
    check("fixed source Poisson estimate",total0,8*S*(4./3.)*(-diameter.imag))
    check("fixed source integrated bound",total0,2**11*S*la.norm(X0)**2)
    check("moving source integrated bound",total,2**11*S*(2*la.norm(X0)**2+2*dercost))
    check("pair mass bound",total,2**54*S*mu)
for n,k in [(1,1),(2,1),(2,2)]:
    for sigma,rho in [(1,1),(1,-1),(-1,1),(-1,-1)]:pair(n,sigma,rho,k)
for name,(n,r) in sorted(stats.items()):print(name,n,f"maximum ratio {r:.8g}")
