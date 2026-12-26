"""Tests for the deterministic field estimates after cutting the signed spin trace."""
from math import pi,sqrt,log
import numpy as np
from numpy.linalg import norm
from graph import close
rng=np.random.default_rng(4001557)

def dephase():
    for n in (12,24,36):
        m=6
        N=n*m
        w=(np.arange(n)-n//2+.5)*2*pi/n
        unitary=np.exp(1j*np.outer(np.arange(n),w))/sqrt(n)
        DFT=np.kron(unitary,np.eye(m))
        close(DFT.conj().T@DFT,np.eye(N))
        p=np.array([.1,.2,.4,.8,1.,1.2])
        E=p[None,:]
        D=np.maximum(abs(w[:,None]),E)
        G0=1/(1j*w[:,None]+E)
        Yfreq=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
        for a,f,d in ((1.,.5,.5),(2.,1.,.5),(.6,.3,.2)):
            def band(b):
                return np.where((D>b/2)&(D<=b),G0,0.)
            G=band(a)
            H=band(f)
            J=band(d)
            # Temporal multiplier with deterministic amplitude <= sqrt(a).
            U=rng.uniform(-1,1,(n,m))*sqrt(a)
            K=DFT.conj().T@(U.ravel()[:,None]*DFT)
            R=np.sqrt(G.ravel())[:,None]*K*np.sqrt(H.ravel())
            Y=np.sqrt(G.ravel())[:,None]*R
            Yt=(DFT@Y).reshape(n,m,N)
            q=max(norm(T,2) for T in Yt)
            # Compute the bound with the exact time kernels.
            kernel=(unitary@G)/sqrt(n)
            # Normalize for the temporal frequency origin, whose phase has modulus one.
            A=np.sum(np.abs(kernel).max(axis=1))
            B=sqrt(abs(H).sum(axis=0).max()/n)
            assert q<=A*np.max(abs(U))*B+1.e-10
            assert A*a<=15*(1.+log(n))
            assert np.max(norm(Yt,axis=2))<=sqrt(np.count_nonzero(G.any(axis=0)))*q+1.e-10
            # Sum all temporal transfers at once.
            C=Y@Y.conj().T
            h=np.zeros((N,N),complex)
            for s in range(n):
                h+=np.roll(C,shift=(m*s,m*s),axis=(0,1))/n
            close(norm(h,2),q*q)
            hc=DFT@h@DFT.conj().T
            offdiag=np.arange(N)//m
            close(hc[offdiag[:,None]!=offdiag[None,:]],0)
            spatial=np.array([.0,.2,.16,.12,.16,.2])
            P=G.any(axis=0).astype(float)
            base=np.zeros((N,N),complex)
            spatial_sum=np.zeros(m)
            diag=np.diag(np.sqrt(J.ravel()))
            for r,v in enumerate(spatial):
                W=np.kron(np.eye(n),np.roll(np.eye(m),r,axis=0))
                base+=v*(diag@W@h@W.T@diag.conj())
                spatial_sum+=v*np.roll(P,r)
            bound=q*q*np.max(spatial_sum*abs(J))
            assert norm(base,2)<=bound+1.e-10
            print("n,a,f,max time operator norm,variance and bound",
                  n,a,f,q,norm(base,2),bound)
def exponents():
    for g in (1.e-8,1.e-18):
        tau=g**.755
        theta=g**1.5
        H=g**.51
        bnds=np.geomspace(theta,1,30)
        for a in bnds:
            for d in bnds:
                s=min(d,a)
                # One hard factor in operator norm, one in Hilbert-Schmidt norm.
                assert sqrt(g/a)*sqrt(s/H)<=1.01*g**.245
                if a>=d:
                    for f in bnds:
                        # Mixed-product variance with a fixed last field.
                        assert g*d*tau*tau/(a*min(a,f)) <= 1.01*g*tau*tau/min(f,d)
                h=tau/sqrt(a)*((1 if a==1 else 0)+sqrt(g))
                assert h<=2.01*g**.505
                assert h*g**(-.345)<=2.01*g**.16
                if a>=d:
                    # Adjacent to a high variation on both sides.
                    assert sqrt(d)*sqrt(g/a)*g**(-.345)<=1.01*g**.155
        print("hard, soft and mixed band powers passed",g)
def twisted():
    # Thermal lower energy signs for two unequal bubbles (and an absent species).
    for a,b in ((1.,1.),(1.17,.76),(2**(1/3),0.)):
        y=np.linspace(.002,8.,400)
        def f(a):
            if not a:return np.zeros(len(y))
            return a-y*np.arctan(a/y)
        v=.7
        x1=v*f(a);x2=v*f(b)
        common=.5*(x1+x2)
        assert np.all(np.log1p(common)>=(np.log1p(x1)+np.log1p(x2))/2.-1.e-13)
        W=common/(1+common)
        # Normalization from linear terms in total susceptibility.
        for r in (.7,1.3):
            d=r*np.cos(y)
            delta=1.e-5
            finite=(np.log1p(common+delta*d)-np.log1p(common-delta*d))/(2*delta)-d
            close(finite,-W*d,1.e-9)
        print("spin radii and max Jensen gap",a,b,np.max(np.log1p(common)-(np.log1p(x1)+np.log1p(x2))/2))
if __name__=="__main__":
    dephase()
    exponents()
    twisted()
    print("PASS (numerical only)")
