#!/usr/bin/env python3
"""Geometry, leakage, rank and trace estimates for different directions."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
import scipy.linalg as la
rng=np.random.default_rng(255446)
stats={}
def check(k,x,y,tol=2e-12):
    assert x<=y+tol*max(1.,abs(x),abs(y)),(k,x,y)
    n,m=stats.get(k,(0,0))
    stats[k]=n+1,max(m,x/y if y else 0.)
def unit(x):
    return x/la.norm(x,axis=-1)[:,None]
def geometry():
    # modestly larger angular spacings for accurate geometric subtractions
    for N,gamma in [(5,.01),(8,.005),(20,1/(8192*20))]:
        A=np.stack(np.meshgrid(np.arange(N),np.arange(N)),axis=-1).reshape(-1,2)
        G=np.c_[-gamma*A,np.ones(len(A))]
        n=unit(G)
        m=60000
        i,j=rng.integers(0,len(A),size=(2,m))
        keep=i!=j
        i,j=i[keep],j[keep]
        D=la.norm(A[i]-A[j],axis=-1)
        a=gamma*D
        x=n[i]
        y=n[j]
        check('ray separation',.8,np.min(la.norm(x-y,axis=-1)/a))
        # tangent motion at a small fraction of the packet spacing
        def move(n):
            u=rng.normal(size=n.shape)
            v=n*(u*n).sum(axis=-1)[:,None]
            d=unit(u-v)*(.005*gamma)
            d0=n*rng.uniform(-1.,1.,size=(len(n),1))*(1e-4*gamma**2)
            return n+d+d0
        x=move(x)
        y=move(y)
        check('squared radius motion',np.max(abs((x*x).sum(axis=-1)-1.)),.001*gamma**2,1e-15)
        # inject random axial displacements of the size given by the curvature bound
        l=rng.uniform(-.0001,.0001,len(i))*a*a
        h=rng.uniform(-.0001,.0001,len(i))*a*a
        x[:,2]+=l
        y[:,2]+=h
        diff=(x-y)
        check('packet separation',.5,np.min(la.norm(diff,axis=-1)/a))
        check('packet curvature',.01,np.min((4.-((x+y)**2).sum(axis=-1))/a**2))
        check('parallelogram error',np.max(abs(2*((x*x).sum(axis=-1)+(y*y).sum(axis=-1))-((x+y)**2).sum(axis=-1)-(diff*diff).sum(axis=-1))),4e-15,0)
        # axial displacement required to reach length 2
        u=x+y
        complete=(4-(u*u).sum(axis=-1))/(u[:,2]+np.sqrt(4.-(u[:,:2]**2).sum(axis=-1)))
        check('required axial mismatch',.001,np.min(abs(complete)/a**2))
        # each transfer is separated by at least 1.6 gamma
        Q=n*2
        z=np.abs(la.norm(Q[:,None]-Q[None,:],axis=-1))
        check('transfer uniqueness',1.6*gamma,z[z>0].min())
def tails():
    for n in [3,6,19,32,85,227]:
        t=np.arange(1,n)
        weights=1./(1+t*t)
        for u in [.1, .5,1.,3.,5.,50.]:
            check('tail norm squared',np.sum(weights[t>=u]),3/u)
        a,b=np.ogrid[-n:n+1,-n:n+1]
        s=a*a+b*b
        check('angular row sum',np.sum(1./s[s>0]),8*(1+np.log(n)))
def matrices():
    for rep in range(120):
        N=4
        pts=np.stack(np.meshgrid(np.arange(N),np.arange(N)),axis=-1).reshape(-1,2)
        n=4
        m=len(pts)*n
        D=rng.uniform(.5,1,m)*rng.choice([-1.,1.],m)
        E=np.zeros((m,m))
        b=10.**rng.uniform(-4,-1)
        for i,x in enumerate(pts):
            for j,y in enumerate(pts):
                if i==j: continue
                dist=la.norm(x-y)
                C=rng.normal(size=(n,n))
                E[i*n:i*n+n,j*n:j*n+n]=b*C/la.norm(C,2)/dist
        err=la.norm(E)**2
        check('cross blocks square sum',err,8*b*b*(1+np.log(N))*m)
        A=E+np.diag(D)
        r=(la.svdvals(A)>.25).sum()
        check('rank loss',m-r,16*err)
        # paired contraction and singular values
        B=la.qr(rng.normal(size=(m,m)))[0]@np.diag(rng.uniform(.5,1,m))
        C=la.qr(rng.normal(size=(m,m)))[0]@np.diag(rng.uniform(.5,1,m))
        K=la.solve(C.T,la.solve(B.T,A).T).T
        check('contraction singular comparison',np.max(la.svdvals(A)/la.svdvals(K)),1.)
        check('large singular count',r,(la.svdvals(16*K)>2.).sum())
        H=rng.normal(size=(m,m))
        U=rng.normal(size=(m,m));U/=la.norm(U,2)
        L=16*K-U-H
        check('mixed cost rank',r,4*la.norm(H)**2+2*la.svdvals(L).sum())
def budgets():
    for p in [5/3+1e-6,1.68,1.73,1.85,2.]:
        mu=min(.001,(p-5/3)/200.)
        ce=1.5+36*mu
        check('narrower than packet width',ce+1,p*ce)
        check('larger total rank',2.5+76*mu,p*ce)
        check('small relative axial scale',2+20*mu,2.5+36*mu)
if __name__=='__main__':
    geometry();tails();matrices();budgets()
    for k,(n,v) in sorted(stats.items()):
        print(f'{k:39s} n={n:5d} max ratio {v:.9g}')
    print('PASS')
