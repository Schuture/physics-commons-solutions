#!/usr/bin/env python3
"""Circle incidence estimates for thin-shell gratings."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from itertools import combinations
import scipy.linalg as la
rng=np.random.default_rng(28570)
stats={}
def check(name,x,y):
    ratio=np.atleast_1d(x)/y
    h=float(ratio.max())
    assert np.isfinite(h) and h<=1+1e-7,(name,h)
    n,v=stats.get(name,(0,0.))
    stats[name]=(n+ratio.size,max(v,h))
def close(name,x,y,tol=1.e-9):
    check(name,abs(x-y),tol*np.maximum(1.,abs(y)))
def lens(x,y):
    return 3*(x*x).sum(axis=-1)+(y*y).sum(axis=-1)-4*(x*y).sum(axis=-1)
def stereo(x,b):
    r=b*(x*x).sum(axis=-1)
    return np.concatenate((2*np.sqrt(b)*x,(r-1)[...,None]),axis=-1)/(1+r[...,None])
def norm(x):
    return la.norm(x,axis=-1)
def unit(n):
    a=rng.uniform(0,2*np.pi,n)
    return np.array([np.sin(a),np.cos(a)]).T
def energy(p):
    return (p*p).sum(axis=-1)-1
def geometry():
    n=np.array([0.,0.,1.])
    for b in 1./32,1./256,1./2048:
        for s in 1./32,1./128,1./512:
            c=b*s*s
            e=.9*c
            N=3000
            x=unit(N)*rng.uniform(.255,.35,(N,1))
            y=2*x+norm(x)[:,None]*unit(N)+rng.uniform(-1.,1.,(N,2))*s*s
            m,mp=stereo(x,b),stereo(y,b)
            check("stereographic local Lipschitz constant",norm(mp-m),2*np.sqrt(b)*norm(y-x))
            p=n*(1+rng.uniform(-.4,.4,(N,1))*c)
            q=m*(2+rng.uniform(-1,1,(N,1))*e)
            qp=mp*(2+rng.uniform(-1,1,(N,1))*e)
            a=p+q
            h=n+2*m
            close("two-transfer formula",energy(h-2*mp),8*b*lens(x,y)/((1+b*norm(x)**2)*(1+b*norm(y)**2)))
            good=(abs(energy(p))<=c)&(abs(energy(a))<=b)&(abs(energy(a))>=b/2)&(abs(energy(a-qp))<=c)
            assert good.sum()>10
            check("first radial perturbation",abs(energy(h)-energy(a)),16*c)
            check("second radial perturbation",abs(energy(h-2*mp)-energy(a-qp)),30*c)
            check("first scaled annulus",abs(norm(x[good])-.5625),.4375)
            check("second scaled annulus",abs(norm(y[good])-2.03125),1.96875)
            check("circle incidence necessary condition",abs(lens(x[good],y[good])),16*s*s)
            check("distance to circle",abs(norm(x[good]-2*y[good]/3)-norm(y[good])/3),256*s*s)
def multiplicity():
    # Perturb both circle equations, including inner and outer near tangencies.
    for scale in 2.**(-22),2.**(-26),2.**(-30):
        for d in [scale,2*scale,.01,.02,.1,.45,.5]:
            x=np.array([.5,0.])
            angle=np.arccos(-d)
            z=x+d*np.array([-d,np.sin(angle)])
            # Equal radii. Rotate the coordinates to x-z direction.
            u0=d
            w=.5**2-u0**2
            assert abs(norm(z)-.5)<1.e-12 and w>=0
            a=rng.uniform(-1,1,100)*2**15*scale**2
            b=rng.uniform(-1,1,100)*2**15*scale**2
            u=u0+(a-b)/(4*d)
            v2=a+.5**2-u*u
            good=v2>=0
            check("first coordinate uncertainty",abs(u-u0),2.**14*scale**2/d)
            check("second coordinate uncertainty",abs(np.sqrt(v2[good])-np.sqrt(w)),2.**22*scale)
            check("multiplicity disk radius",np.hypot(u[good]-u0,np.sqrt(v2[good])-np.sqrt(w)),2.**23*scale)
def pairs():
    for R in 7,11,17,23:
        # Integer grid gives many exact incidences at y=x and y=3x.
        points=np.array([(i,j) for i in range(-R,R+1) for j in range(-R,R+1)])
        norms=norm(points)
        x=points[(norms<=R)&(norms>=R/8)]
        y=points[(norms>0)&(norms<=R)]
        a=abs(lens(x[:,None],y[None,:]))
        for tol in [0.,1.]:
            incidence=(a<=tol)
            count=incidence.sum()
            check("incidence total",count,16*R**(8/3))
            edges={}
            m=0
            for yj,mask in zip(y,incidence.T):
                ind=np.flatnonzero(mask)
                if len(ind)==0:continue
                m+=1
                r=x[ind]-2*yj/3
                order=ind[np.argsort(np.arctan2(r[:,1],r[:,0]))]
                for h,t in zip(order,order[1:]):
                    key=(min(h,t),max(h,t))
                    edges[key]=edges.get(key,0)+1
            close("edges plus occupied circles",sum(edges.values())+m,count)
            check("simple edge count",len(edges),6*len(x)+8*(m*len(x))**(2/3))
            check("sample edge multiplicity",max(edges.values()),32.)
    # Check the random coloring step in weighted incidence counting exactly.
    R=8
    x=rng.uniform(-.65,.65,(27,2))
    y=rng.uniform(-1.,1.,(31,2))
    a,b=rng.uniform(.2,1.,27),rng.uniform(.2,1.,31)
    mat=(abs(lens(x[:,None],y[None,:]))<1/R**2)
    cells=lambda x:np.unique(np.floor(x*R),axis=0,return_inverse=True)[1]
    i,j=cells(x),cells(y)
    A,B=np.bincount(i,weights=a),np.bincount(j,weights=b)
    expected=0.
    for k in range(len(A)):
        for l in range(len(B)):
            prob=(a[i==k]/A[k]) @ mat[np.ix_(i==k,j==l)] @ (b[j==l]/B[l])
            expected+=A[k]*B[l]*prob
    close("weighted representatives",expected,a@mat@b)
def graphs():
    for N in 9,13,25:
        # A simple graph on a convex polygon, with known crossings.
        all_edges=list(combinations(range(N),2))
        for _ in range(16):
            G=[e for e in all_edges if rng.random()<.9]
            E=len(G)
            C=sum(a<c<b<d or c<a<d<b for (a,b),(c,d) in combinations(G,2))
            p=min(1.,6*N/E)
            check("thinned crossing estimate",p*p*E,3*p*N+p**4*C)
            check("solved crossing estimate",E,6*N+8*(C*N*N)**(1./3.))
    for _ in range(50):
        k,n=19,37
        V=rng.uniform(0.,1.,(k,n))
        V[rng.random((k,n))<.7]=0
        X=V*np.exp(1j*rng.uniform(-np.pi,np.pi,(k,n)))
        check("two-step Schur estimate",la.norm(X,2)**2,(V.T@V).sum(axis=0).max())
def sums():
    for t in range(10,801,5):
        e=2.**(-t)
        b=2.**np.arange(-t,1,dtype=float)
        z=np.minimum(2.,2.**23*e/b)
        check("one-third moment",(b**(1./3.)*z).sum(),2.**26*e**(1./3.))
        check("optimized sum of minimum",np.minimum(e/np.sqrt(b),e**(5./6.)*b**(1./6.)).sum(),16*e**(7./8.))
        Q=la.norm(np.minimum(e,np.sqrt(e)*b**(2./3.)*e**(1./3.))*np.sqrt(b)/b,1)
        check("critical scale",Q,16*e**(7./8.))
geometry()
multiplicity()
pairs()
graphs()
sums()
for name,(n,h) in sorted(stats.items()):print(name,n,f"maximum ratio {h:.7g}")
