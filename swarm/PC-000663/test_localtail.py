"""Checks for the almost-sure local support and quantitative band estimates."""
import numpy as np
from scipy.linalg import eigh_tridiagonal,eigh
from math import log
from test_chain import spins,hamiltonian
from test_resonance import mono

def projective(rng):
    # Projective angle after two i.i.d. matrices has a bounded density.
    for W in [.2,1.,3.]:
        m=32000
        direction=.27
        a=np.ones(m)*np.cos(direction); b=np.ones(m)*np.sin(direction)
        low=np.zeros(m)
        growth=[]
        for k in range(200):
            t=rng.uniform(-2*W,2*W,m)+.8
            x,y=t*a-b,a
            r=np.hypot(x,y)
            low+=np.log(r)
            a,b=x/r,y/r
            if k==1:
                angle=np.arctan2(b,a)%np.pi
                v=np.histogram(angle,bins=32,range=(0.,np.pi))[0]
                assert max(v)<m*.8
            if k in (19,99,199): growth.append(low.mean()/(k+1))
        print("transfer growth W",W,"20 100 200"," ".join("%.6g"%z for z in growth))
        assert growth[-1]>0.
        t=.33; theta=1.9
        def u(th):
            a,b=np.cos(th),np.sin(th)
            return np.arctan2(a,t*a-b)
        J=1/((t*np.cos(theta)-np.sin(theta))**2+np.cos(theta)**2)
        assert abs(J-(u(theta+1.e-6)-u(theta-1.e-6))/2.e-6)<1.e-8
        h=rng.uniform(-W,W,40)
        z=.2*W
        M=np.diag(h-1)+.5*np.diag(np.ones(39),1)+.5*np.diag(np.ones(39),-1)
        x=np.array([1.,0.])
        for c in h:
            x=np.array([2*(z-c+1)*x[0]-x[1],x[0]])
        y=np.linalg.inv(z*np.eye(40)-M)[0,-1]
        assert abs(y*x[0]-2)<1.e-8

def averaging(rng):
    # Check a transition flow count across a central block.
    n=84; mid=np.arange(31,53)
    W=1.7; E=-1.
    off=np.ones(n-1)*.5
    for i in range(5):
        h=rng.uniform(-W,W,n)
        h[mid]=rng.uniform(-.03,.03,len(mid))
        def count(t):
            x=h.copy()
            x[mid]+=t
            return np.sum(eigh_tridiagonal(x-1,off,eigvals_only=True)<E)
        assert count(-1.35)-count(1.35)>=len(mid)-4
        # tr P(E) spectral averaging gives the parameter Jacobian one.
        H=np.diag(h-1)+np.diag(off,1)+np.diag(off,-1)
        j=38
        keep=np.arange(n)!=j
        v=H[j,keep]
        B=H[np.ix_(keep,keep)]
        def tune(z):
            f=np.linalg.solve(z*np.eye(n-1)-B,v)
            return z+1.-v@f,1.+f@f
        t,jac=tune(E)
        if abs(t)<50:
            H[j,j]=t-1
            e,P=eigh(H)
            k=np.argmin(abs(e-E))
            assert abs(e[k]-E)<1.e-11 and abs(jac*P[j,k]**2-1.)<1.e-8
            assert abs((tune(E+1.e-7)[0]-tune(E-1.e-7)[0])/2.e-7/jac-1)<2.e-6
    print("local spectral flow, conditional one-field Jacobian and weights passed")

def transfer(rng):
    n=19; j=8; W=.91
    h=rng.uniform(-W,W,n); K=mono(h)
    vals,U=eigh(K)
    p=U[j]**2; q=U[j-1]**2
    s=.3
    g=np.array([np.linalg.inv(K[j:,j:]-e*np.eye(n-j))[0,0] for e in vals])
    assert np.max(abs(U[j]+.5*g*U[j-1]))<5.e-7
    A=np.sum(q*(q/p)**s)
    for low in range(n):
        for high in range(low+1,n+1):
            m=slice(low,high)
            assert q[m].sum()**(1+s)<=A*p[m].sum()**s+1.e-14
    print("neighbor spectral weights Holder constant %.8g"%A)
    # Supported vectors whose residual fits the frequency interval
    # supply weight at the observation site or its neighbor.
    n=220; j=100; W=5.
    h=rng.uniform(-W,W,n)
    K=mono(h)
    val,U=eigh(K)
    ntest=0
    for d in [21,41,61]:
        s=31
        idx=np.arange(j+d,j+d+s)
        H=K[np.ix_(idx,idx)]
        t,F=eigh(H)
        for k in range(s):
            err=.5*np.hypot(F[0,k],F[-1,k])
            if err>.0001: continue
            mask=abs(val-t[k])<1.e-3
            proj=(U[idx,:][:,mask].T)@F[:,k]
            assert proj@proj>=1-(err/1.e-3)**2-1.e-10
            # polynomial recursion on eigenfunction amplitudes
            assert np.max(abs(.5*U[j+1,:]+.5*U[j-1,:]-(val-h[j]+1)*U[j,:]))<1.e-11
            ntest+=1
    print("localized eigenvector tests",ntest)
    assert ntest>0

def birthday(rng):
    for n,eta in [(20,.01),(50,.002),(125,.0005)]:
        counts=[]
        probs=[]
        for i in range(1000):
            p=np.sort(rng.uniform(0.,1.,n))
            # Keep points separated from all previously kept ones.
            accepted=[]
            for u in p:
                if not accepted or u>accepted[-1]+eta:
                    accepted.append(u)
            q=rng.uniform(0.,1.,n)
            disjoint=sum(min(eta,1.-u) for u in accepted)
            assert disjoint>=eta*(len(accepted)-1)-1.e-12
            miss=not np.any((q[:,None]-p>=0.)&(q[:,None]-p<eta))
            probs.append((1.-disjoint)**n)
            counts.append(miss)
        print("birthday",n,"width",eta,"miss frequency %.4g mean bound %.4g"%(np.mean(counts),np.mean(probs)))
        assert np.mean(counts)<=np.mean(probs)+.035

def vacuum():
    n=7; j=3; N=1<<n
    h=np.array([.3,0.,-.12,.33,-.72,.66,.19])
    H=hamiltonian(h)[0]
    x=spins(n)
    eig,U=eigh(H)
    E,V=eigh(mono(h))
    u=.3; z=.35
    f=lambda d:(d>=u)&(d<=u+z)
    M=U.T@(U*x[:,j,None])
    A=U@(M*f(eig[:,None]-eig[None,:]))@U.T
    B=2*np.outer(V[j],V[j])*f(E[:,None]-E[None,:])
    idx=N-1-2**np.arange(n-1,-1,-1)
    assert np.linalg.norm(V.T@A[np.ix_(idx,idx)]@V-B)<1.e-10
    w=np.vdot(B,B)/N
    assert 0<w<=np.vdot(A,A)/N
    print("vacuum compression weight %.7g <= product weight %.7g"%(w,np.vdot(A,A)/N))

if __name__=='__main__':
    rng=np.random.default_rng(23385)
    projective(rng)
    averaging(rng)
    transfer(rng)
    birthday(rng)
    vacuum()
