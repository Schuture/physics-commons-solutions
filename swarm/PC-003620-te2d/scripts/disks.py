#!/usr/bin/env python3
"""Diagnostics for equal-area disks. Geometry and moments adapted from the supplied
seed2/wg3-lower2d/scripts/disks.py. The Schur and deformation tests use both polarizations.
"""
from math import exp,sqrt,hypot,pi
from itertools import product
import numpy as np
from scipy.optimize import brentq
from scipy.special import j1
rng=np.random.default_rng(180)

def geometry():
    a=.0001
    g=.02
    m=.5-g/(4*(1-g))
    assert 1/(1-g)/10000<.001
    assert .999/(1+g)>.97 and 1/(.999*(1-g))<1.04
    assert m*.97>.47
    assert hypot(1.04,1.001)<1.5
    assert (1.04**2+1.001**2)/4<.55
    assert 1/sqrt(2*pi)<.399
    assert .47-.02-.4>.049
    assert 2*sqrt(2)*4.*exp(16*a)*1.02<13
    assert (1-g)-2*13*a>.5
    assert 6.5*(.55+.16)<5
    assert 26*5*a*a<.001
    assert 5*2*a/(1-.001)<.02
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
    B=4.
    k=2*np.arange(4000)+1
    s=k*pi/(2*B)
    t=np.linspace(-B,B,201)
    c=8*B/pi**2*np.cos((k-1)*pi/2)/k**2
    err=max(abs(np.sin(t[:,None]*s)@c-t))
    assert err<.0003 and sum(abs(c))<=B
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
        for z in product([-.0002,0,.0002],repeat=2):
            H=(Z@(np.exp(1j*q@np.array(z))[:,None]*(q[:,:,None]*q[:,None,:]).reshape(len(q),4))).real
            hess.append(np.abs(H).sum(1))
        peak=max(peak,1.02*np.max(hess,axis=0).mean()/g)
    assert peak<13.
    print('Sine multiplier truncation error and max translated Hessian ratio',err,peak)

def disks(m):
    # Pitch one. The density on [0,m]^2 integrates to m^2.
    C=.010;D=.009;w=2*pi/m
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
    assert np.max(abs((cx-u)/(v-u)-.5))<.02/(4*.98)
    assert np.max(abs((cy-y0)/(y1-y0)-.5))<.02/(4*.98)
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
def transfer():
    # Both physical multipliers with scalar matrix potential. Test the
    # matched low block at exact eigenvalues of either pencil.
    from scipy.linalg import block_diag, eigh, eigvalsh
    from numpy.linalg import norm
    maxtransfer=maxstrain=maxschur=0
    tests=0
    for n in (15,26):
        for delta in (.001,.02,.09):
            for rep in range(30):
                angle=rng.random(n)*2*pi
                radius=rng.uniform(.8,1.25,n)
                radius[0]=1
                radius[n//2:]=2+rng.random(n-n//2)*3
                p=np.stack([radius*np.cos(angle),radius*np.sin(angle)],axis=1)
                I=np.eye(n)
                low=radius<2
                def herm():
                    z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
                    return z+z.conj().T
                A,B=herm(),herm()
                B[low[:,None]&low[None,:]]=A[low[:,None]&low[None,:]]
                scale=delta/max(norm(A,2),norm(B,2))
                m1=I+scale*A
                m2=I+scale*B
                tt=delta*delta
                C=rng.normal(size=(2,2))
                C=np.eye(2)+tt*C/norm(C,2)
                p2=p@C
                for te in [False,True]:
                    def kinetic(z):
                        D=np.vstack([np.diag(q) for q in z.T])
                        return (D@D.T) if te else (D.T@D)
                    def lift(m):return block_diag(m,m) if te else m
                    Q=kinetic(p)
                    R=kinetic(p2)
                    M,N=lift(m1),lift(m2)
                    L=np.flatnonzero(np.tile(low,1+int(te)))
                    H=np.flatnonzero(np.tile(~low,1+int(te)))
                    def schur(M,z):
                        S=Q-z*M
                        D=S[np.ix_(H,H)]
                        C=S[np.ix_(H,L)]
                        assert min(abs(eigvalsh(D)))>=.5
                        return S[np.ix_(L,L)]-C.conj().T@np.linalg.solve(D,C)
                    z=.75+.5*rng.random()
                    diff=norm(schur(M,z)-schur(N,z),2)
                    assert diff<=7*delta**2
                    maxschur=max(maxschur,diff/delta**2)
                    a,b,d=eigvalsh(Q,M),eigvalsh(Q,N),eigvalsh(R,M)
                    for u,v,cap in [(a,b,8),(b,a,8),(a,d,40),(d,a,40)]:
                        for t in u[(u>=.75)&(u<=1.25)]:
                            r=min(abs(v-t))/tt
                            assert r<=cap
                            if cap==8:maxtransfer=max(maxtransfer,r)
                            else:maxstrain=max(maxstrain,r)
                            tests+=1
                    if te:
                        big=np.kron(np.linalg.inv(C),I)
                        assert norm(big.T@R@big-Q)<1e-10
                        assert norm(big.T@M@big-M,2)<=10*tt
                    else:
                        assert norm((R-Q)@np.linalg.inv(Q),2)<3*tt
    print('spectral matches, max Schur / delta^2, max shift / delta^2, max strain / delta^2')
    print(tests,maxschur,maxtransfer,maxstrain)
def scales():
    # Check the small contrast comparisons in log units.
    for ell in (3e8,3.1e8,1e9,1e12):
        u=2*(np.log(1e10)+ell)/3
        h2=2*(np.log(pi/2)-u)
        assert u>=1e8
        assert np.log(8)-2*ell<=np.log(1e-8)+h2
        assert np.log(2e-7)+h2>=-3e8-4*ell/3
    for d in np.geomspace(1e-10,.1,60):
        e=d/(2+d)
        eta=.002*d
        assert (1-eta)*e>.39*d
        assert 2*eta/((1-eta)*e)<.02
        assert eta+(1+eta)*e<=d
    print('contrast and period comparisons passed')
if __name__=='__main__':
    geometry()
    derivative()
    for m in (15,25,40,60):disks(m)
    transfer()
    scales()
