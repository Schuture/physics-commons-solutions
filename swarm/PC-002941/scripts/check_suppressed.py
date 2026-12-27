"""Small model of cell controls for the order 5 and order 6 examples.
Centre quadrature for mutual terms, exact Newton self energies, center
quadrature for self moments, and only neighbor cubes through one cell.
The infinite-system proof uses the actual ball integrals and all cubes.
"""
from itertools import product
import numpy as np
from scipy.special import j0,exp1,erfc
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
from stealth import cutoff,lattice
pi=np.pi

def phi(r,d):
    return -np.log(r)/(2*pi) if d==2 else 1/(4*pi*r)

def green(d):
    # The symbol is (1-X^2)/|q|^2 with X(q)=cutoff(|q|,.12).
    # Subtract Phi analytically for the radial interpolation.
    r=np.linspace(0,3.1,650)
    k,w=leggauss(200)
    k=(k+1)*5; w=w*5
    M=np.outer(r,k)
    # small r finite parts use expansions at r=0
    sr=r.copy(); sr[0]=1
    if d==2:
        y=exp1(sr*sr/4)/(4*pi)-phi(sr,d)
        y[0]=(np.log(4)-np.euler_gamma)/(4*pi)
        y+=j0(M)@(w*(np.exp(-k*k)-cutoff(k,.12)**2)/k/(2*pi))
    else:
        y=(erfc(sr/2)-1)/(4*pi*sr)
        y[0]=-1/(4*pi*np.sqrt(pi))
        y+=np.sinc(M/pi)@(w*(np.exp(-k*k)-cutoff(k,.12)**2)/(2*pi*pi))
    return CubicSpline(r,y,bc_type=('clamped','natural'))

def calc(d,h,a,G):
    # h=1 or 2 for N=4+h
    size=9
    e=np.eye(d)
    Z=np.concatenate([np.zeros((1,d)),e[:(d if h==2 else 0)],-e[:1]])*.18
    g=len(Z)-1
    ss=1.5
    derivative=-1/(2*pi*ss) if d==2 else -1/(8*pi*ss**2)
    Y=np.array([np.ones(g+1),*Z.T][:g])
    M=derivative*Y[:,:g]
    inv=np.linalg.inv(M)
    near=np.array(list(product((-1,0,1),repeat=d)))
    def obs(A):
        H=np.stack([lattice(a*X) for X in A.T],1)
        x=(Z[None,:,None,:]+(H[:,:,None]+a*A[:,:,None]*np.array([-1,1]))[:,:,:,None]*e[0]).reshape(size,-1,d)
        i0=np.arange(size)
        y=x[(i0[:,None]+near[None,:,0])%size]+near[None,:,None,:]
        u=x[:,:,None,None,:]
        v=y[:,None,:,:,:]
        dist=np.linalg.norm(u-v,axis=-1)
        self=(dist<1e-15)
        dist[self]=a/4
        weights=phi(dist,d)+G(dist)
        weights[self]=phi(a/4,d)+(1/(8*pi) if d==2 else .2*phi(a/4,d))+G(0)
        weights/=2*a**(2-d)
        av=(u+v)/2
        second=((u[...,0]**2-u[...,1]**2)+(v[...,0]**2-v[...,1]**2))/2
        J=weights.sum((1,2,3))
        B=np.sum(weights[...,None]*av,axis=(1,2,3))
        C=np.sum(weights*second,axis=(1,2,3))
        return np.c_[J,B][:,:g],(B[:,0] if h==1 else C),H
    A0=np.full((size,g+1),ss)
    J0,B0,_=obs(A0)
    def solve(A):
        for it in range(15):
            J,B,H=obs(A)
            R=(J-J0)@inv.T
            if abs(R).max()<2e-11:break
            A[:,:g]-=R
        assert abs(R).max()<2e-10
        return A,B,H,it
    A=A0.copy()
    A[:,-1]+=np.random.default_rng(2941).uniform(-.005,.005,size)
    A,B,H,it=solve(A)
    k=2*pi/size
    gap=abs(np.sum(np.exp(-1j*k*(np.arange(size)[:,None]+Z[:,0]+H))*np.cos(k*a*A)))
    assert gap<1e-11
    Hdiff=[]
    for j in range(size):
        for i in range(g):
            dh=1.e-4
            DA=np.zeros_like(A)
            DA[j,i]=dh
            Hdiff.append(((obs(A+DA)[0]-obs(A-DA)[0])@inv.T/(2*dh)).ravel())
    jac=np.linalg.norm(np.stack(Hdiff).T-np.eye(g*size),np.inf)
    eps=1.e-4
    A=A0.copy(); A[:,-1]+=eps
    Ap,P,_,_=solve(A)
    A=A0.copy(); A[:,-1]-=eps
    Am,M,_,_=solve(A)
    slope=(P-M).mean()/(2*eps)
    pred=derivative*(-.18 if h==1 else 2*.18**2)
    print('d,N,a',d,4+h,a,'Jacobian error',jac,'iterations',it,'gap',gap,'jet ratio',slope/pred)
    assert jac<.12 and abs(slope/pred-1)<.05

for d in (2,3):
    G=green(d)
    for h in (1,2):
        for a in (.003,.001):
            calc(d,h,a,G)
