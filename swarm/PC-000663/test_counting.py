"""Checks of the two-measurement transport criterion."""
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import expm
from test_chain import spins,hamiltonian
rng=np.random.default_rng(780943)

def ht(A):
    return A.conj().T

def trace(A):
    return np.trace(A)/len(A)

def hnorm(A):
    return norm(A,'fro')/len(A)**.5

def run():
    maxerr=0
    maxratio=0
    for n in (4,5,6):
        s=spins(n)
        I=np.eye(len(s))
        h=rng.uniform(-2.,2.,size=n)
        H=hamiltonian(h)[0]
        E,X=eigh(H)
        gap=E[:,None]-E[None,:]
        unit=lambda t: (X*np.exp(1j*t*E))@ht(X)
        def alpha(t,A):
            U=unit(t)
            return U@A@ht(U)
        v=rng.normal(size=2);v/=norm(v)
        def half(i):
            Z=np.diag(s[:,i+1:].sum(axis=1))
            G=np.kron(np.eye(2**(i+1)),hamiltonian(h[i+1:])[0])
            assert norm(Z@G-G@Z)<1.e-12
            return v[0]*Z+v[1]*G
        def phi(Q,t,z):
            U=expm(1j*z*Q)
            return U@alpha(t,ht(U))
        l,r=0,n-2
        Q=half(l)
        R=half(r)
        for t in (.25,2.7,10.):
            V,Y=eigh(Q)
            d=(V[:,None]-V[None,:]).ravel()
            p=(np.abs(ht(Y)@unit(t)@Y)**2).ravel()/len(Y)
            assert abs(sum(p)-1)<1.e-13
            assert abs((d*d)@p-hnorm(alpha(t,Q)-Q)**2)<1.e-12
            for z in (.04,.6,1.1):
                c=phi(Q,t,z)
                maxerr=max(maxerr,abs(trace(c)-p@np.exp(1j*z*d)))
                u=expm(1j*z*Q)
                w=expm(1j*z*R)
                a=phi(R,t,z)
                assert norm(c@alpha(t,u@ht(w))-u@ht(w)@a)<1.e-11
                assert norm(phi(Q,t+.7,z)-c@alpha(t,phi(Q,.7,z)))<1.e-11
                assert abs(trace(c).imag)<1.e-12
                comm=norm(Q@R-R@Q,2)
                A=expm(1j*z*(Q-R))
                assert norm(A-u@ht(w),2)<=.5*z*z*comm+1.e-12
                x=1j*z*(Q-R)
                assert hnorm(A-I-x)<=.5*hnorm(x@x)+1.e-12
            # Concentration of the observed classical distribution using independent copies.
            for B in (.25,1.):
                k=6./B
                wts=np.round(d,11)
                keys,ind=np.unique(wts,return_inverse=True)
                p0=np.bincount(ind,weights=p)
                delta=keys[:,None]-keys[None,:]
                mass=max(p0@(np.abs(delta)<=B))
                g=p0@np.exp(-.5*(delta/B)**2)@p0
                assert g>=np.exp(-2)*mass**2-1.e-13
                maxratio=max(maxratio,mass**2/g)
        # fixed vectors F_z=g_z times an arbitrary dephased observable
        a,t=.45,3.1
        z=.72
        F=lambda x: expm(1j*x*Q)@(X*rng.uniform(-1.,1.,size=len(X)))@ht(X)
        F1,F2=F(z+a),F(z)
        b=expm(1j*z*Q)
        y=ht(b)@F1@ht(F2)@b
        assert norm(phi(Q,t,a)@alpha(t,y)-y)<1.e-11
        D=expm(1j*z*R)
        Fr=D@ht(b)@F2
        assert norm(phi(R,t,z)@alpha(t,Fr)-Fr)<1.e-11
        # Restricting to the balanced sector retains time reversal
        if n%2==0:
            idx=np.where(s.sum(axis=1)==0)[0]
            c=phi(Q,t,a)[np.ix_(idx,idx)]
            assert abs(trace(c).imag)<1.e-11
        print("size",n,"quarter-time second moment",round(hnorm(alpha(.25,Q)-Q)**2,7))
    assert maxerr<1.e-12
    print("characteristic function error",f"{maxerr:.3g}","max concentration ratio",round(maxratio,6))

def spectral():
    # Positive even Abel averages are decreasing in the scale by spectral resolution.
    a=rng.normal(size=12)
    p=rng.random(len(a));p/=sum(p)
    w=(a[:,None]-a[None,:]).flatten()
    q=np.outer(p,p).flatten()
    ans=[]
    for t in (.01,.5,2.,10.,1.e3,1.e8):
        x=q@(1/(1+t**2*w*w))
        ans.append(x)
        assert x>=p@p-1.e-13
    assert all(x>=y for x,y in zip(ans,ans[1:]))
    print("Abel averages",np.round(ans,6))
    # fourth moment of centered charge densities in disjoint cells
    maxratio=0
    for n in (2,4,6,8):
        h=rng.uniform(-1,1,n)
        q=hamiltonian(h)[0]+np.diag(spins(n).sum(axis=1))
        ratio=hnorm(q@q)/n
        maxratio=max(maxratio,ratio)
        assert ratio<10
    print("fourth moment square-root per site",round(maxratio,5))

if __name__=='__main__':
    run()
    spectral()
