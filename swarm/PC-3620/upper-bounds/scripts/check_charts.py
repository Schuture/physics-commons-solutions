#!/usr/bin/env python3
"""Momentum charts and weighted graph comparison, including two polarizations."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import scipy.linalg as la
from math import sqrt,pi
rng=np.random.default_rng(4937)
stats={}
def test(name,a,b,tol=3e-11):
    assert a<=b+tol*max(1,abs(b)),(name,a,b)
    n,w=stats.get(name,(0,0))
    stats[name]=(n+1,max(w,a/b if b>1e-14 else 0.))
def equal(name,a,b):
    test(name,la.norm(a-b),1e-10*max(1.,la.norm(b)),1e-13)
def adj(A):
    return A.conj().T
def unit(X):
    return X/la.norm(X,axis=-1,keepdims=True)
def frame(p,s):
    d=np.sqrt(1-np.sum(p*p))
    return np.vstack((np.eye(2)-np.outer(p,p)/(1+d),-s*p))
def G(p):
    return 1/np.sqrt(2*np.sqrt(1-p@p))
def random_hermitian(n):
    Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    Z=(Z+adj(Z))*.5
    return Z/la.norm(Z,2)
def weight(H,t,a):
    l,U=la.eigh(H)
    return (U*(abs(l)+t)**a)@adj(U)
def spectral(H,t):
    v,U=la.eigh(H)
    return U[:,np.abs(v)<t]
def geometry():
    n=180000
    pts=unit(rng.normal(size=(2,n,3)))
    L=1/128
    shifts=rng.uniform(-L/2,L/2,size=(n,3))
    c=unit(np.round((pts-shifts)/L)*L)
    same=np.sum(c[0]*c[1],axis=1)>=0
    ax=unit(c[0]+np.where(same,1,-1)[:,None]*c[1])
    test('angular pair cap',.66,min(abs(np.sum(ax*pts[0],axis=1)).min(),abs(np.sum(ax*pts[1],axis=1)).min()))
    test('chart center variation',la.norm(pts-c,axis=2).max(),.03)
    w=np.cross(pts,ax)
    test('transverse radius',la.norm(w,axis=2).max(),.75)
    E=rng.uniform(-1/256,1/256,n)
    x=pts[0]*np.sqrt(1+E[:,None])
    z=(x*ax).sum(axis=1)
    p=x-ax*z[:,None]
    d=np.sqrt(1-(p*p).sum(axis=1))
    a=z-d
    test('direction shift',np.max(la.norm(pts[0]-(p+ax*d[:,None]),axis=1)/np.maximum(abs(a),1e-15)),2)
    test('congruence length',np.max(np.sqrt(z+d)),2)
    test('inverse length',np.max(1/np.sqrt(z+d)),2)
    equal('exact normalization',E,(z+d)*a)
    for h in [1e-4,.0007,.001]:
        x0=np.array([.58,.62,.58])
        x0=x0/la.norm(x0)
        D=(x0-shifts)/L
        near=(np.min(abs(D-np.round(D-.5)-.5),axis=1)*L<h).mean()
        test('grid boundary empirical',near,2**14*h)
        # coordinate slab on the sphere, sampled by the same normal law
        test('fixed edge empirical',np.mean(abs(pts[0,:,1]-.83)<2*h),32*h)
    for i in range(1200):
        s=(-1)**i
        p=unit(rng.normal(size=2))*rng.uniform(0,.82)
        R=frame(p,s)
        z=s*np.sqrt(1-p@p)
        v=np.r_[p,z]
        equal('orthonormal polarizations',adj(R)@R,np.eye(2))
        equal('range of frame',R@R.T,np.eye(3)-np.outer(v,v))
        p2=p+unit(rng.normal(size=2))*rng.uniform(.000001,.02)
        test('frame variation',la.norm(frame(p2,s)-R,2),32*la.norm(p-p2))
        da=rng.uniform(-.01,.01)
        vm=unit(np.r_[p,z+s*da])
        T=frame(vm[:2],s)/sqrt(2*abs(z)+da)
        test('weighted frame variation',la.norm(T-G(p)*R,2),64*abs(da))
def comparison():
    # One physical sector and its padded strip; a few simulated edge mismatches.
    for j in range(120):
        n=13
        e=rng.uniform(.002,.03)
        t=e**(5/3)
        s=(-1)**j
        nc=1 if j%4 in [0,1] else 3
        pol=nc if nc==1 else 2
        p=rng.uniform(-.42,.42,(n,2))
        d=np.sqrt(1-(p*p).sum(axis=1))
        a=rng.normal(scale=e*1.8,size=n)
        a[0]=.04*t
        a[n//2:]*=8
        a=np.clip(a,-.22,.22)
        z=s*(a+d)
        E=z*z-d*d
        V=np.kron(random_hermitian(n),np.eye(nc))
        geom=np.arange(n)<n-2
        phys=(abs(a)<.12)&(np.arange(n)!=n-3)
        def multipliers(i):
            m=G(p[i])*(frame(p[i],s) if nc>1 else np.ones((1,1)))
            y=unit(np.r_[p[i],z[i]])[:2]
            w=(frame(y,s) if nc>1 else np.ones((1,1)))/sqrt(s*z[i]+d[i])
            return m*geom[i],w*phys[i],np.eye(pol)*sqrt(s*z[i]+d[i])
        mats=[multipliers(i) for i in range(n)]
        M,W,Z=[la.block_diag(*(x[k] for x in mats)) for k in range(3)]
        A=np.diag(np.repeat(a,pol))
        L=A-e*adj(M)@V@M
        Csharp=A-e*adj(W)@V@W
        Zphys=Z[:,np.repeat(phys,pol)]
        R=W@Zphys
        C=np.diag(np.repeat(E[phys],pol))-e*adj(R)@V@R
        equal('physical sector isometry',adj(R)@R,np.eye(R.shape[1]))
        equal('padded diagonal identity',adj(Zphys)@Csharp@Zphys,C)
        equal('diagonal equation in sector',Csharp@Zphys,la.lstsq(adj(Zphys),C)[0])
        D=weight(L,t,-.5)
        dC=weight(C,t,-.5)
        F=W-M
        Delta=D@(Csharp-L)@D
        equal('difference weights',Delta,-e*D@(adj(M)@V@F+adj(F)@V@M+adj(F)@V@F)@D)
        T=weight(L,t,.5)@Zphys@dC
        equal('cross weight transfer',adj(T)@D@adj(W)@V@W@D@T, dC@adj(R)@V@R@dC)
        eps=.125
        rnk=np.sum(la.svdvals(Delta)>eps)
        missing=np.sum((geom&~phys)&(abs(a)<4*t))*pol
        test('count after removing free complement',np.sum(abs(la.eigvalsh(L[np.ix_(np.repeat(geom,pol),np.repeat(geom,pol))]))<t),spectral(C,16*t).shape[1]+rnk+missing)
        # relative estimate on the subspace avoiding large singular values
        ev,U=la.eigh(Delta)
        for high in [t,4*t,16*t,128*t]:
            Y=spectral(C,high)
            avoid=adj(U[:,abs(ev)>eps])@weight(L,t,.5)@Zphys@Y
            if Y.shape[1]:
                good=Y@la.null_space(avoid)
                if good.shape[1]:
                    test('graph transfer off bad rank',la.norm(weight(L,high,.5)@Zphys@good,2),6*sqrt(high))
            P=spectral(L,high)
            if P.shape[1]:
                test('free diagonal on window',la.norm(A@P,2),high+e)
                test('bounded smooth error',la.norm(np.diag(np.minimum(1,abs(np.diag(A))))@P,2),min(1,high+e))
        test('two-edge contraction',la.norm(adj(D@F.T).T,2),la.norm(D,2)*la.norm(F,2))
    for j in range(120):
        n=16
        e=rng.uniform(1e-5,3e-4)
        far=np.diag(rng.choice([-1,1],n)*rng.uniform(1/256,2,n))
        H0=la.block_diag(np.diag(rng.normal(scale=e,size=n)),far)
        H=H0-e*random_hermitian(2*n)
        C=H[:n,:n]
        test('annulus Schur',min(abs(la.eigvalsh(H))),min(abs(la.eigvalsh(C)))+512*e*e)
def axial():
    # Exact quadrature of a sharp strip leakage, full z on finite matrices.
    n=19
    for rep in range(120):
        e=rng.uniform(.002,.04)
        a=e*rng.uniform(.04,1.)
        b=e*rng.uniform(.12,9.)
        base=rng.normal(size=n)*.35
        V=random_hermitian(n)
        L=np.diag(base)-e*V
        ev,U=la.eigh(L)
        edge=rng.random(n)<.2
        if not np.any(edge): edge[0]=True
        stops=np.sort(np.r_[-ev-a,-ev+a,-base-b,-base+b,-base-b/2,-base+b/2])
        M1=M2=R=0.
        for l,h in zip(stops[:-1],stops[1:]):
            z=(l+h)*.5
            P=U[:,abs(ev+z)<=a]
            X=abs(z+base)
            band=edge&(X>b/2)&(X<=b)
            M1+=(h-l)*la.norm(P[edge,:])**2
            M2+=(h-l)*la.norm((V@P)[edge,:])**2
            R+=(h-l)*la.norm(P[band,:])**2
        equal('transverse boundary density',M1,2*a*edge.sum())
        equal('potential at boundary',M2,2*a*la.norm(V[edge,:])**2)
        test('shrinking boundary on-energy',R,min(M1,8*(a*a*M1+e*e*M2)/b**2))
        test('bad rank at edge via square sum',R*b/a,2*b*edge.sum())
if __name__=='__main__':
    geometry()
    comparison()
    axial()
    print('Equality ratios use absolute error relative to tolerance.')
    for label,(n,m) in sorted(stats.items()):
        print(f'{label:44s} n={n:5d} max ratio {m:.7g}')
    print('PASS')
