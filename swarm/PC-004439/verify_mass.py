#!/usr/bin/env python3
"""Small checks of velocity clustering and joint analytic restoration in MASS.
The random tests are consistency checks. Tiny geometric cutoffs are scaled
to keep the test on double precision matrices meaningful.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from math import pi,log,exp
from itertools import product,combinations
import numpy as np
from numpy.linalg import det,norm
from scipy.linalg import expm,eigvals
from scipy.optimize import linear_sum_assignment
from verify_kam import spin_basis
from verify_sensitivity import spectrum,minsep
from verify_encoder import basis,project

rng=np.random.default_rng(443943)

def kick(n):
    x,s=spin_basis(n)
    return expm(-1j*sum(w*z for w,z in zip(rng.uniform(.02,.21,n),x))),s

def prod(U,s,d):
    return U*np.exp(-1j*s@d)

def br(s):
    return s[:,:-1]*s[:,1:]

def velocities(U,s):
    z,Q=spectrum(U)
    vel=abs(Q.T)**2@s
    return z,Q,vel

def smallest(v):
    return min(norm(a-b,np.inf) for i,a in enumerate(v) for b in v[:i])

def leading():
    # Check the cleared velocity discriminant on a roots-of-unity grid.
    # Product over all levels of mobility along xi uses P'_w and lambda.
    n=2
    k,s=kick(n)
    D=len(k)
    J=.32
    q=np.exp(-1j*br(s)[:,0]*J)
    base=np.array([2.,1.])
    xi=np.array([1/3,1/9])
    v=s@xi
    order=np.argsort(-(s@base))
    def expected(K):
        # det(U)^{2(D-1)} times disc(U)^{2(D-1)} times
        # i^{D(D-1)} times squared limiting differences of velocities
        d=det(K)
        b=np.array([det(K[np.ix_(order[:r],order[:r])]) for r in range(1,D)])
        return (d*np.prod(b)**2)**(2*(D-1))*np.prod([(1j*(a-bb))**2
            for ia,a in enumerate(v) for bb in v[:ia]])
    freq=2*(D-1)*(s.sum(axis=0)+2*sum(s[order[:r]].sum(axis=0) for r in range(1,D)))
    m=4*D**2*(D-1)+1
    loc=2*pi*np.arange(m)/m
    S=np.stack(np.meshgrid(loc,loc),axis=-1).reshape(-1,n)
    worst=0.
    for shift in [0.,.6]:
        K=k*(q*np.exp(1j*shift*(s@xi)))
        # Integrate on a larger torus to limit cancellation at this coefficient.
        scale=1.8
        U=K[None,:,:]*(np.exp(1j*S@s.T)*scale**(s@base))[...,None,:]
        z,Q=np.linalg.eig(U)
        sp=np.einsum("bij,bji,j->bi",np.linalg.inv(Q),Q,v)
        p=np.prod(z[:,:,None]-z[:,None,:]+np.eye(D),axis=2)*z
        H=1j*p[:,:,None]*p[:,None,:]*(sp[:,:,None]-sp[:,None,:])
        i,j=np.triu_indices(D,1)
        out=np.prod(H[:,i,j]**2,axis=1)
        actual=np.mean(out*np.exp(-1j*(S@freq)))/scale**(base@freq)
        err=abs(actual-expected(K))/abs(expected(K))
        worst=max(worst,err)
        assert norm(freq,np.inf)<m
    print("velocity polynomial leading frequency",freq,"relative coefficient error",worst)
    assert worst<5.e-6

def group_points(z,epsilon):
    rest=set(range(len(z)))
    groups=[]
    while rest:
        S=[rest.pop()]
        for i in S:
            near=sorted(j for j in rest if abs(z[i]-z[j])<=epsilon)
            rest.difference_update(near)
            S.extend(near)
        groups.append(np.array(S))
    return groups

def restricted(z,Q,v,indices):
    sub=v[indices]
    return np.max(np.ptp(sub,axis=0))

def cluster_power(vel,cut):
    # Largest cubical cluster, all coordinate widths <= cut
    choices=[[b for b in set(v)] for v in vel.T]
    return max(sum(np.all((vel>=t)&(vel<=np.array(t)+cut),axis=1))
               for t in product(*choices))

def tests():
    worst=np.zeros(9)
    hist=set()
    for _ in range(80):
        # Three pieces with velocity clusters of nontrivial multiplicity
        k,s=kick(3)
        a=rng.integers(1,4)
        h=np.array([.28,.81,.52])
        h[:a]=rng.uniform(-.003,.003,a)
        U=k*np.exp(-1j*s@h)
        z,Q,v=velocities(U,s)
        z1,P,v1=velocities(U*np.exp(-1j*br(s)@rng.uniform(1.e-8,2.e-8,2)),s)
        entries=[]
        child=1
        for j in range(3):
            zz=np.diag([1.,-1.])
            arr=(Q.conj().T@np.diag(s[:,j])@Q).diagonal().real
            axis=np.max(abs(arr))
            entries.append(np.linalg.norm(project(Q,np.diag(s[:,j]))-project(P,np.diag(s[:,j])),2))
            if 2*axis<=.4: child*=2
        err=max(entries)
        eps=.002
        diameter=.12
        if diameter+2*eps>.4 or len(z)*3*(err/eps)**2>=1: continue
        upper=cluster_power(v1,diameter)
        hist.add((int(upper),child))
        assert upper<=child
        for qdim in [1,upper]:
            sub=next(np.array(p) for p in combinations(range(len(z)),qdim)
                     if restricted(z1,P,v1,np.array(p))<=diameter)
            low=v1[sub].min(axis=0)-eps
            hi=v1[sub].max(axis=0)+eps
            ok=np.all((v>=low)&(v<=hi),axis=1)
            outside=norm(Q[:,~ok].conj().T@P[:,sub])**2
            worst[0]=max(worst[0],outside/(qdim*3*(err/eps)**2))
            assert np.count_nonzero(ok)>=qdim and np.count_nonzero(ok)<=child
            worst[1]=max(worst[1],np.ptp(v[ok],axis=0).max()/.4)
        for group in group_points(z,.06):
            worst[2]=max(worst[2],np.max(abs(z[group,None]-z[group]))/(.06*len(z)))
            # product labels and sum of per-child differences
            for i in group:
                for j in group:
                    worst[3]=max(worst[3],np.max(abs(v[i]-v[j]))-max(
                        abs(v[i,b]-v[j,b]) for b in range(3)))
        # All individual direction, power and Jacobian comparisons
        T=1.1
        for r in (1,2,4,8):
            u=rng.uniform(1.,2.,r)
            ratios=u[1:]/u[0]
            jac=np.eye(r)*u[0]
            jac[:,0]=np.r_[1.,ratios]
            worst[4]=max(worst[4],abs(det(jac)/u[0]**(r-1)-1))
            worst[5]=max(worst[5],max([.5]+list(ratios))/2.)
            p=rng.uniform(.1,50.,r)
            worst[6]=max(worst[6],sum(p)**.8/sum(p**.8))
            worst[7]=max(worst[7],(sum(p)+T*sum(p))/((1+T)*sum(p)))
        # conditionally close chord event compared with ratio test
        ds=abs(z[:,None]-z)+np.eye(len(z))
        dd=np.max(abs(v[:,None]-v),axis=-1)
        L=np.max(dd/np.sqrt(ds))
        worst[8]=max(worst[8],(smallest(v)/L)**2/minsep(z))
    print("cluster dimension vs product",sorted(hist))
    print("leakage, diameter, cluster path, product geometry, radial Jacobian and range,"
          " powers, linear load, velocity/gap ratios",worst)
    assert max(worst)<1.00001 and max(worst[[3,4]])<1.e-10
    assert len(hist)>=2 and max(t[0] for t in hist)>1

def interpolation():
    worst=np.zeros(10)
    n=4
    h=np.array([.38,.12,1.01,.41])
    k,s=kick(n)
    # Split 1+2+1 pieces. At the origin the chain factors.
    j=np.array([0.,.64,0.])
    h0=s@h+br(s)@j
    z0,Q0,vel=velocities(k*np.exp(-1j*h0),s)
    gaps=abs(z0[:,None]-z0)
    cut=.10
    groups=group_points(z0,cut)
    assert max(map(len,groups))>1
    W=minsep(z0)
    V=smallest(vel)
    for _ in range(150):
        xi=rng.uniform(-1,1,n)
        if smallest((vel@xi)[:,None])>V/(4*len(z0)**2):
            break
    bv=vel@xi
    assert smallest(bv[:,None])>V/(4*len(z0)**2)
    radial=br(s)@np.array([1.e-6,0.,rng.uniform(.5,2.)*1.e-6])
    directional=s@xi
    y=-log(max(abs(radial)))
    def get(v,off=0.):
        U=k*np.exp(-1j*(h0+v*radial+off*directional))
        z=eigvals(U)
        ix,jx=linear_sum_assignment(abs(z0[:,None]-z))
        return z[jx]
    for phase in np.exp(2j*pi*np.arange(16)/16):
        z=get(20*phase,phase*exp(-y))
        worst[0]=max(worst[0],np.max(abs(z-z0))/(cut/4))
        for group in groups:
            poly=np.poly(z[group])
            worst[1]=max(worst[1],norm(poly,1)/3**len(group))
    angles=2*pi*np.arange(16)/16
    for v in (0.,.51,1.04,1.76,2.):
        U=k*np.exp(-1j*(h0+v*radial))
        z,Q=spectrum(U,z0)
        vels=abs(Q.T)**2@s@xi
        circ=exp(-y)*np.exp(1j*angles)
        zs=np.array([get(v,d) for d in circ])
        a,b=np.empty_like(z),np.empty_like(z)
        for g in groups:
            poly=np.poly(z[g])
            deriv=sum(np.poly(line[g])/d for line,d in zip(zs,circ))/len(circ)
            worst[2]=max(worst[2],norm(deriv,1)/(exp(y)*3**len(g)))
            a[g]=np.polyval(deriv,z[g])
            b[g]=np.polyval(np.polyder(poly),z[g])
        worst[3]=max(worst[3],max(abs(a-1j*z*b*vels)))
        for i,q in enumerate(groups):
            for r in groups[:i+1]:
                pair=np.unique(np.r_[q,r])
                l=len(pair)
                if l<2: continue
                ii,jj=np.triu_indices(l,1)
                u,w=pair[ii],pair[jj]
                num=a[u]*z[w]*b[w]-a[w]*z[u]*b[u]
                analytic=1j*z[u]*z[w]*b[u]*b[w]*(vels[u]-vels[w])
                worst[4]=max(worst[4],max(abs(num-analytic)))
                logF=2*sum(np.log(abs(analytic)))
                worst[5]=max(worst[5],logF/(40*l**3*(y+n*n)))
                if not v:
                    worst[6]=max(worst[6],-logF/(40*l**3*(y+n*n-log(V*W))))
                threshold=min(abs(vels[u]-vels[w]))
                worst[7]=max(worst[7],(logF-2*log(threshold))/(40*l**3*(y+n*n)))
                worst[8]=max(worst[8],max(abs(analytic))/(4**l*n))
            # contour matching by normal separation
            worst[9]=max(worst[9],np.max(abs(z[q]-z0[q]))/(3*exp(-y)))
    print("joint radial clusters",list(map(len,groups)))
    print("containment, polynomial, derivative ratios, two identities,"
          " upper, base, smallness, pair and motion ratios",worst)
    assert max(worst)<1.0001 and max(worst[[3,4]])<5.e-8

def budget():
    worst=np.zeros(11)
    # fixed exponents, log units. a0 is the exponent paid by the fallbacks.
    for k,theta,a0,a,ap,B in [
            (4.,.55,.61,.67,.74,.6),(2.,.78,.82,.86,.89,.33),
            (1.2,.891,.925,.939,.944,.056),(1.02,.995,.996,.997,.998,.01)]:
        assert 1/k<theta<a0<a<ap<1
        chi=k*theta-B
        delta=.99/k
        b=(1+ap**k)/2
        bp=(1+b)/2
        gain=ap**(-B)
        # can choose large fixed K; use a gain-dependent value
        D=1.e4/(gain-1.)
        margin=1+10./D
        loss=1+1/(D*log(2.))
        c0=(gain-1)*(1-bp)**theta/10
        r=(1-bp)
        for z in [0.,1.e-6,.01,.02,.2,.5,.8,1.,2.,1.e4]:
            s=max(r,z/margin)/loss
            worst[0]=max(worst[0],(z**theta+2*c0)/(gain*s**theta))
        worst[1:7]=np.maximum(worst[1:7],[k*delta,theta/a0,a0/a,a/ap,ap**k/b,1/chi])
        for _ in range(300):
            m=rng.integers(2,9)
            A=rng.uniform(.0,500.,m)
            K=np.log(rng.integers(1,1000,m))
            cost=A+D*K
            parent=max(0.,max(A)+10*sum(K)-r)+D*sum(K)
            worst[7]=max(worst[7],parent/(margin*sum(cost)))
            worst[8]=max(worst[8],sum(np.ceil(cost))/(loss*sum(cost)))
        # F terms, keeping the logarithm of each cutoff
        for h in (1.e18,1.e27,1.e69):
            F=10*h**k
            worst[9]=max(worst[9],(b*F+log(3.))/(bp*F))
            worst[10]=max(worst[10],8*log(h)/((1-bp)*F))
    print("inductive tail ratio, geometric powers, cost, rounding, cutoff and reserve ratios",worst)
    assert max(worst)<1

if __name__=="__main__":
    print("seed 443943")
    leading()
    tests()
    interpolation()
    budget()
