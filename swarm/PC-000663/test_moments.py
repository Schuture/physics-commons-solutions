"""Numerical checks of the tail proof. Single-threaded by run.sh."""
from math import log, exp, comb, factorial
from itertools import product
import numpy as np
from numpy.linalg import norm
from test_chain import spins, hamiltonian

rng=np.random.default_rng(17128321)

def comm(H,O):
    return H@O-O@H

def paths():
    worst=0.
    tested=0
    for n in (2,4,6):
        pairs=n//2
        H0,_,bonds=hamiltonian(np.zeros(n))
        sp=spins(n)
        Z=[np.diag(s) for s in sp.T]
        J=[1j*comm(b,Z[i+1]) for i,b in enumerate(bonds)]
        w=rng.normal(size=n)
        h=rng.normal(size=n)
        Hh=H0+np.diag(sp@h/2)
        q=[a/2*z for a,z in zip(h,Z)]
        for i,b in enumerate(bonds):
            q[i]=q[i]+b+Z[i]@Z[i+1]/4
        E=[1j*comm(q[i],q[i+1]) for i in range(n-1)]
        for typ,O in enumerate((Z[0],J[0],sum(J))):
            # propagation starting at spin, first current, or current sum
            weights=w.copy() if typ<2 else np.array([1,0]*pairs)
            D=np.diag(sp@weights/2)
            length=n-1-int(typ>0)
            d=9
            coeff=[O.astype(complex)]
            polynomials=[]
            X=O
            for r in range(length+d+1):
                if r>=length: polynomials.append(coeff[r-length])
                if r>=length:
                    ell=sp[:,0]!=0
                    for i in range(pairs):
                        ell &= (sp[:,2*i]!=sp[:,2*i+1])
                    for high in coeff[r-length+1:]:
                        assert norm(high[ell][:,::-1][np.arange(sum(ell)),np.where(ell)[0]])<1.e-8
                nxt=[comm(Hh,a) for a in coeff]+[np.zeros_like(O,dtype=complex)]
                for t,a in enumerate(coeff): nxt[t+1]+=comm(D,a)
                coeff=nxt
                if r==length+d: break
                X=comm(Hh,X)
                assert norm(X)/np.sqrt(len(X))<(30*(r+1)/log(r+3))**(r+1)
            for s in product([1,-1],repeat=pairs):
                lab=np.kron(s,[1,-1])
                row=np.where(np.all(sp==lab,axis=1))[0][0]
                col=len(sp)-1-row
                val=np.array([P[row,col] for P in polynomials])
                if typ==2:
                    if min(s)>0:
                        assert np.min(val.imag/(pairs**np.arange(d+1)))>=.9999*2**(1-pairs)
                        assert max(abs(val.real))<1.e-9
                    continue
                S=np.cumsum((lab*weights).reshape(pairs,2).sum(axis=1))
                terms=np.repeat(S,2)[:-1]
                assert abs(abs(val[0])-2**(1-pairs))<1.e-13
                e=np.polynomial.polynomial.polyfromroots(terms[:-1])[::-1] if n>2 else np.ones(1)
                a=np.convolve(e,val)[:d+1]
                b=val[0]*S[-1]**np.arange(d+1)
                err=max(abs(a-b))/(1+max(abs(b)))
                worst=max(worst,err)
                tested+=d+1
                assert err<2.e-9
        # normalized energy/spin current relation after shifting every field
        for shift in (-3.,.5):
            for i in range(n-1):
                M=1j*comm(q[i]+shift*Z[i]/2,q[i+1]+shift*Z[i+1]/2)
                N=E[i]+shift*J[i]/2
                for l in range(6):
                    assert norm(M-N)<1.e-10*(1+norm(N))
                    M=comm(Hh+shift*sum(Z)/2,M)
                    N=comm(Hh,N)
    print("minimal paths and homogeneous recurrence",tested,"relative error",f"{worst:.4g}")

def signed_grid():
    # All sign choices form a norming mesh in a small two-dimensional example.
    m=17
    xy=rng.normal(size=(m,3))
    xy=xy[:,:2]/norm(xy,axis=1)[:,None]
    pts=np.array([[0.,0.]])
    for v in xy/m:
        pts=np.concatenate([pts+v,pts-v])
    from scipy.spatial import cKDTree
    cube=.17
    axis=np.linspace(-cube,cube,81)
    zz=np.array(list(product(axis,repeat=2)))
    mesh=cKDTree(pts).query(zz)[0].max()+cube/80*2**.5
    assert mesh<.013
    # check homogeneous interpolation by polarization of grouped orientations
    d=5; r=2
    a=pts[rng.integers(len(pts),size=(2000,r))].reshape(-1,2*r)/cube
    exps=np.array([s for s in product(range(d+1),repeat=2*r) if sum(s)==d])
    multi=lambda s: factorial(sum(s))/np.prod([factorial(q) for q in s])
    U=np.prod(a[:,None,:]**exps[None,:,:],axis=2)*np.array(list(map(multi,exps)))
    B=np.array([1,1j,1,-1j])
    b=np.prod(B[None,:]**exps,axis=1)*np.array(list(map(multi,exps)))
    w=np.linalg.lstsq(U.T,b,rcond=None)[0]
    V=rng.normal(size=(2*r,20))
    error=norm(w@((a@V)**d)-(B@V)**d)/(1+norm((B@V)**d))
    assert error<1.e-10 and np.sum(abs(w))<100**d
    print("orientation mesh",round(mesh,5),"complex extrapolation",f"{error:.3g}")


def torus():
    worst=0
    minratio=1
    for r,M in [(1,9),(2,4),(3,3),(4,2)]:
        modes=[0]+[j*s for j in range(1,M+1) for s in (1,-1)]
        alphas=np.array([a for a in product(modes,repeat=r) if sum(map(abs,a))<=M])
        N=len(alphas)
        rd=np.array([[modes.index(t) for t in a] for a in alphas])
        assert np.max(rd.sum(axis=0))<=2*M*N/r+1.e-8
        assert np.mean(np.sum(alphas**2,axis=1))<=6*M**2/r
        d=max(1,M//2)
        assert sum(np.sum(abs(alphas),axis=1)>=d)>=N/2
        # prefix-dependent grids, including nonproduct rows
        for rep in range(6):
            theta={}
            for idx in rd:
                for i in range(r):
                    pre=tuple(idx[:i])
                    if pre not in theta:
                        L=1+2*(M-sum(abs(modes[t]) for t in pre))
                        theta[pre]=rng.random()+2*np.pi*(np.arange(L)+.2*rng.random(L))/L
            nodes=np.empty((N,r))
            ld=0.
            for j,idx in enumerate(rd):
                for i in range(r):
                    u=theta[tuple(idx[:i])]
                    t=u[idx[i]]
                    nodes[j,i]=t
                    ld+=np.log(abs(np.exp(1j*t)-np.exp(1j*u[:idx[i]]))).sum()
            sign,val=np.linalg.slogdet(np.exp(1j*nodes@alphas.T))
            worst=max(worst,abs(val-ld))
            assert worst<1.e-9
        # projected volume tail bound for a discrete test spectrum
        a=rng.uniform(0,5,size=50)
        p=rng.random(len(a)); p=p/sum(p)
        for j in range(1,12):
            c=np.dot(p,a**(2*j))**(1/(2*j))
            D=np.dot(p,a**(4*j))**(1/(4*j))
            assert .5*(c/D)**(4*j)<=sum(p[a>c/2])
            minratio=min(minratio,c/D)
        print("torus rank, radius, dimension, ratio",r,M,N,round(np.mean(np.sum(alphas**2,axis=1))*r/M**2,4))
    print("log determinant error",f"{worst:.3g}","min moment ratio",round(minratio,5))
    t=rng.uniform(-np.pi,np.pi,size=120000)
    u=rng.uniform(-np.pi,np.pi,size=len(t))
    for f in (.001,.01,.08,.3,1.):
        x=-np.log(abs(np.exp(1j*t*f)-np.exp(1j*u*f)))
        assert np.mean(x)<3+2*log(1/f)
    for k in (4,10,70,100,400,704):
        for m in range(k+1):
            val=(k-m)*log(m+3)
            assert val<=k*log(8*k/log(k+2))
    print("circle entropy estimate, path count, shift argument checked")

if __name__=="__main__":
    paths()
    signed_grid()
    torus()
