"""Tests for equal disks matching a prescribed low-frequency response.
Uses much coarser spatial meshes than the existence proof for the Newton test.
"""
from math import exp,sqrt,hypot,pi
from itertools import product
import numpy as np
from scipy.optimize import brentq
from scipy.special import j1
rng=np.random.default_rng(180)

def geometry():
    a=.002
    g=.126
    m=.5-g/(4*(1-g))
    assert 1/(1-g)/2000<.001
    assert .999/(1+g)>.887 and 1/(.999*(1-g))<1.15
    assert m*.887>.411
    assert hypot(1.15,1.001)+.41<2
    assert (1.15**2+1.001**2)/4<.59
    assert 1/sqrt(2*pi)<.399
    assert .411-.008-.399>.0039
    assert 2*sqrt(2)*2.1*exp(8.4*a)*1.126<8
    assert (1-g)-16*a>.8
    assert 4*(.59+.16)<3.1
    assert 4*(1.25)**2*3.1*a*a<.0001
    assert 3.1*1.25*a/(1-.0001)<.008
    worst=0.
    for step in (1,2,4,8,15,20,50):
        t=(np.arange(6000)+.5)/6000
        for c in (0.,-.05,-.15,-.25):
            rho=1-g*np.tanh(step*(t-.5-c))
            avg=np.average(t,weights=rho)
            assert abs(avg-.5)<=.5-m
            assert np.average((t-avg)**2,weights=rho)<.25
            worst=max(worst,abs(avg-.5))
    print('Max centroid coordinate deviation and bound',worst,.5-m)

def derivative():
    B=2.1
    k=2*np.arange(4000)+1
    s=k*pi/(2*B)
    t=np.linspace(-B,B,201)
    c=8*B/pi**2*np.cos((k-1)*pi/2)/k**2
    err=max(abs(np.sin(t[:,None]*s)@c-t))
    assert err<.0002 and sum(abs(c))<=B
    peak=0.
    for n in (3,5,10):
        q=np.array([a for a in product(range(-n,n+1),repeat=2) if 0<sum(t*t for t in a)<=n*n])*B/n
        coef=rng.normal(size=q.shape[0])+1j*rng.normal(size=q.shape[0])
        x=np.arange(80)/80*(2*pi*n/B)
        xy=np.array(list(product(x,x)))
        Z=np.exp(1j*(xy@q.T))*coef[None,:]
        G=-(Z@q).imag
        g=np.linalg.norm(G,axis=1).mean()
        hess=[]
        for z in product([-.004,0,.004],repeat=2):
            H=(Z@(np.exp(1j*q@np.array(z))[:,None]*(q[:,:,None]*q[:,None,:]).reshape(len(q),4))).real
            hess.append(np.abs(H).sum(1))
        peak=max(peak,1.126*np.max(hess,axis=0).mean()/g)
    assert peak<8.
    print('Sine multiplier truncation error and max translated Hessian ratio',err,peak)

def disks(m):
    # Pitch one. The density on [0,m]^2 integrates to m^2.
    C=.062;D=.059;w=2*pi/m
    def f(y):return y+D*(1-np.cos(w*y))/w
    line=np.arange(m+1)
    ends=np.rint(f(line)*m).astype(int)
    def inv(g,x):return brentq(lambda t:g(t)-x,-1e-10,m+1e-10)
    ys=np.array([inv(f,n/m) for n in ends])
    assert max(abs(ys-line))<=1/(2*m*(1-C-D))
    assert min(np.diff(ys))>=1-1/(m*(1-C-D))
    boxes=[]
    for y0,y1,count in zip(ys[:-1],ys[1:],np.diff(ends)):
        dy=y1-y0
        integral=(np.sin(2*w*y1)-np.sin(2*w*y0))/(2*w)
        def col(x):return (f(y1)-f(y0))*x+C*integral*np.sin(w*x)/w
        xs=np.array([inv(col,r) for r in range(count+1)])
        assert max(np.diff(xs))<=1/((1-C-D)*dy)
        assert min(np.diff(xs))>=1/((1+C+D)*dy)
        for u,v in zip(xs[:-1],xs[1:]):boxes.append([u,v,y0,y1])
    u,v,y0,y1=np.array(boxes).T
    def js(q,y):return y*np.sin(q*y)/q+np.cos(q*y)/(q*q)
    def ks(q,y):return -y*np.cos(q*y)/q+np.sin(q*y)/(q*q)
    I=(np.sin(w*v)-np.sin(w*u))/w
    J=(np.sin(2*w*y1)-np.sin(2*w*y0))/(2*w)
    M=(v-u)*(f(y1)-f(y0))+C*I*J
    assert np.max(abs(M-1))<1e-10
    cx=(v*v-u*u)/2*(f(y1)-f(y0))+C*J*(js(w,v)-js(w,u))
    cy=(v-u)*((y1*y1-y0*y0)/2+D*(ks(w,y1)-ks(w,y0)))+C*I*(js(2*w,y1)-js(2*w,y0))
    cent=np.array([cx,cy]).T
    assert np.max(abs((cx-u)/(v-u)-.5))<.126/(4*.874)
    assert np.max(abs((cy-y0)/(y1-y0)-.5))<.126/(4*.874)
    r=1/sqrt(2*pi)
    # Match all modes in a small symmetric frequency cut.
    q=np.array([[i,j] for i in range(0,4) for j in range(-3,4)
                if (i>0 or j>0) and i*i+j*j<=10])
    target=np.zeros(len(q),complex)
    target[(q[:,0]==1)&(np.abs(q[:,1])==2)]=C/4
    target[(q[:,0]==0)&(q[:,1]==1)]=D/(2j)
    q=w*q;d=r*np.linalg.norm(q,axis=1)
    amp=2*j1(d)/d
    z=cent.copy()
    err=[]
    for k in range(4):
        val=amp[:,None]*np.exp(-1j*(q@z.T))/(m*m)
        res=target-val.sum(1)
        err.append(max(abs(res)))
        left=(-1j*val[:,:,None]*q[:,None,:]).reshape(len(q),-1)
        A=np.r_[left.real,left.imag]
        b=np.r_[res.real,res.imag]
        inc=A.T@np.linalg.solve(A@A.T,b)
        newz=z+inc.reshape(-1,2)
        new=amp*np.mean(np.exp(-1j*q@newz.T),axis=1)
        assert np.max(abs(new-target)-.5*np.linalg.norm(q,axis=1)**2*np.max(np.sum((z-newz)**2,axis=1)))<1e-12
        z=newz
    ux=z[:,0];uy=z[:,1]
    clears=min(np.min(z) for z in [ux-u,v-ux,uy-y0,y1-uy])-r
    assert clears>0 and err[-1]<1.e-11
    print('Disk count, moment errors, wall clearance, node displacement',
          m*m,np.array(err),clears,max(np.linalg.norm(z-cent,axis=1)))
def spectral():
    peak=0.
    for h in (.1,.01,.0001):
        x=np.linspace(-3.,3.,100)
        J=1+abs(x*x-1)/h**2
        A=rng.normal(size=(100,100))
        A=A+A.T
        A[abs(x[:,None]-x[None,:])<=2.1]=0.
        r=np.linalg.norm(A/np.sqrt(J[:,None]*J),2)/np.linalg.norm(A,2)/h
        assert r<=7
        peak=max(peak,r)
    assert 2/sqrt(1.05**2-1)<7
    assert 4*1.01*234**(2/3)/pi*exp(-56/3)*14+2.e-8<7.e-6
    assert 1.35e-4/8**(4/3)>=8.e-6 and .033/8**(4/3)>.002
    print('Max relative high-mode error divided by h',peak)
    print('Geometry, residual and width constants passed.')
if __name__=='__main__':
    geometry()
    derivative()
    for m in (15,25,40,60):disks(m)
    spectral()
