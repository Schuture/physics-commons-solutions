"""Independent checks of pair force, shape integral, moving metrics and the
non-monotone spectral concentration estimate. All results numerical.
"""
import numpy as np
from scipy import linalg as la
from scipy.special import roots_legendre
from math import pi,sqrt
rng=np.random.default_rng(336028)
tau=.04
r=.4
v=4*pi*r**3/3
ell=.125
far=2*(12/(4*pi))*.85**-4*68/8**4
own=3*sqrt(.8)/(4*pi*1.05**4)
row=4*(1/4+2+6+8)/.99**4
leading=2*tau*v**2*(own-far)*ell**3*1.e-8
print('inverse fourth power row, own, far, excess, response margin',row,own,far,own-far,leading)
assert row<68 and own-far>.1 and leading>1.e-14
assert 1.08*ell/.99<.15
def K(x):
    u=x/la.norm(x)
    return (np.eye(3)-3*np.outer(u,u))/(4*pi*la.norm(x)**3)
def grad(x,p):
    d=la.norm(x)
    n=x/d
    t=n@p
    return -3*((p@p-3*t*t)*n+2*t*(p-t*n))/(4*pi*d**4)
worst=0.
smallest=1.
samples=[]
for i in range(120):
    z=np.array([1.,0.,0.])+tau*(rng.random(3)-rng.random(3))
    p=rng.normal(size=3);p/=la.norm(p)
    w=grad(z,p)
    dif=np.array([p@(K(z+x)-K(z-x))@p for x in np.eye(3)*1.e-5])/2.e-5
    worst=max(worst,la.norm(w-dif))
    smallest=min(smallest,la.norm(w))
    if i%25==0:samples.append((z,p,-tau*w/la.norm(w)))
print('central difference error, minimum gradient norm',worst,smallest)
assert worst<1.e-8 and smallest>own
# Direct shape integration on the shell where DX is supported. P b is
# the field of two equivalent point dipoles exactly, since x is outside both.
def integrate(z,p,motion,N=24):
    q,w=roots_legendre(N)
    rad=.425+.025*q
    a=2*pi*np.arange(2*N)/(2*N)
    mu=q[:,None]
    b=np.sqrt(1-mu**2)
    n=np.stack([b*np.cos(a),b*np.sin(a),mu+0*a],axis=-1).reshape(-1,3)
    dw=np.repeat(w,2*N)*pi/N
    s=0.
    c=0.
    for x,l in zip(rad,w*.025):
        t=(.45-x)/.05
        der=-6*t*(1-t)/.05
        def field(y):
            d=la.norm(y,axis=1)
            m=y/d[:,None]
            return (p-3*m*(m@p)[:,None])*v/(4*pi*d[:,None]**3)
        U=field(x*n)+field(x*n+z)
        M=der*((n@motion)[:,None,None]*np.eye(3)-motion[None,:,None]*n[:,None,:]-motion[None,None,:]*n[:,:,None])
        Y=np.einsum('jab,jb->ja',M,U)
        s+=l*x*x*dw@np.sum(U*Y,axis=1)
        c+=l*x*x*dw@(Y@p)
    return s,c
for z,p,m in samples:
    s,c=integrate(z,p,m)
    force=-2*v*v*grad(z,p)@m
    print('shape integral, analytical force, constant cancellation',s,force,c)
    assert abs(s-force)<1.e-11 and abs(c)<1.e-11
# Independently sum forces in a random periodic array, clipping distant images.
def checkimages():
    pts=np.array(list(np.ndindex(3,3,3)))*1.04+rng.uniform(-.01,.01,(27,3))
    ps=rng.normal(size=pts.shape)
    p0=np.array([la.qr(rng.normal(size=(3,3)))[0][:,0] for _ in pts])
    centers=pts[:,None,:]+ell*(p0[:,None,:]*np.array([-.5,.5])[None,:,None]+rng.uniform(-.02,.02,(27,2,3)))
    vv=0.;mut=0.
    shifts=(np.array(list(np.ndindex(5,5,5)))-2)*3.12
    for i,p in enumerate(ps):
        x=(centers[i,1]-centers[i,0])/ell
        n=-grad(x,p)/la.norm(grad(x,p))
        vv+=-n@grad(x,p)
        dr=(centers[i,1]-centers[None,:,:,:]-shifts[:,None,None,:])/ell
        mask=np.ones(dr.shape[:-1],bool);mask[62,i]=False
        dr=dr[mask];d=la.norm(dr,axis=1)
        u=dr/d[:,None]
        y=np.broadcast_to(ps[None,:,None,:],mask.shape+(3,))[mask]
        yp=y@p;yn=y@n;yu=np.sum(y*u,axis=1)
        up=u@p;un=u@n
        mut+=np.sum(3*(un*(yp-5*up*yu)+up*yn+(n@p)*yu)/(4*pi*d**4))
    w=np.sum(ps**2)
    print('periodic per-p-squared, partner, truncated rest',vv/w,mut/w)
    assert vv/w>=own and abs(mut/w)<far
checkimages()
# Quadratic Taylor bounds along one parameter in the transformed metric.
emax=0
for i in range(100):
    DX=rng.normal(size=(3,3))
    DX*=2/la.norm(DX,2)
    M=np.trace(DX)*np.eye(3)-DX-DX.T
    for s in (-.01,.01):
        F=np.eye(3)+s*DX
        V=la.inv(F)
        A=la.det(F)*(V@V.T)
        emax=max(emax,la.norm(A-np.eye(3)-s*M,2)/s**2,
                 la.norm(la.inv(A)-np.eye(3)+s*M,2)/s**2)
print('metric and inverse max quadratic remainder',emax)
assert emax<500
# Quotient masses, generalized eigenvalues, variation of first-j sums,
# integration by parts for clipped eigenvalues through a nonmonotone change.
def spectrum(t):
    C=np.diag([.2,.6,1.,1.1,1.27,1.31,1.47,1.5])
    dx=r*.45*np.cos(2*pi*t)
    L=U*np.array([1,0,-1,0,1,-1,0,1,0,-1])
    Q=np.eye(10)+dx*L@U.T
    Qinv=la.inv(Q)
    A=C@Qinv[:8,:8]@C
    B=la.inv(Qinv[:8,:8])
    return la.eigvalsh(A,B)
U=la.qr(rng.normal(size=(10,10)))[0]
h=1/2000
y=np.array([spectrum(x) for x in np.linspace(0,1,2001)])
s=y.cumsum(axis=1)
second=(s[2:]-2*s[1:-1]+s[:-2])/h**2
vel=np.diff(y,axis=0)/h
print('max absolute second difference of sums',np.max(abs(second)))
assert np.max(second)<1.e4
clip=(np.min(y,axis=0)+np.max(y,axis=0))/2
for half in [1.e-3,.01,.1]:
    z=np.clip(y-clip[None,:],-half,half)
    parts=h*np.sum(np.diff(z,axis=0)/h*vel,axis=0)
    tv=half*(np.abs(np.diff(vel,axis=0)).sum(axis=0)+abs(vel[0])+abs(vel[-1]))
    assert np.all(parts<=tv+1.e-10)
    print('clipping bound, max ratio',half,max(parts/tv))
# Exponents of the induction constants via logs
for l2 in (16,20,50,100,500):
    assert 121*(1+3*l2)*np.log(2)<(2.**l2)*.5
print('induction logarithmic inequality and all checks passed')
