"""Small-angle and diameter tests for two successive denominators."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(150323)

def unit(x):
    return x/norm(x,axis=-1)[...,None]
def localized(R):
    a=1./(1000*R)
    L=np.log(100*R); eta=.01/R**2
    # Integrate the length of a small latitude arc against the clipped
    # reciprocal, including the tangent latitude through a pole.
    worst=[]
    for h in (0.,1.e-9,.1,1.,1.97,1.9999999,2.,2.001):
        z0=max(-1.,-h/2.)
        theta0=np.arccos(z0)
        for delta in [0.,.3,-.95,2.]:
            theta=min(np.pi,max(0.,theta0+delta*a))
            x=np.cos(theta)
            width=np.arcsin(a*.5)*2.
            lim1=np.cos(min(np.pi,theta+width))
            lim2=np.cos(max(0.,theta-width))
            z=np.linspace(lim1,lim2,12001)
            rad=np.sqrt(np.maximum(0.,1-z*z))
            if abs(np.sin(theta))<1.e-12:
                angle=2*np.pi+z*0.
            else:
                threshold=(1-a*a/2-x*z)/np.maximum(1.e-30,rad*np.sin(theta))
                angle=2*np.arccos(threshold.clip(-1.,1.))
            arc=rad*angle
            assert np.max(arc)<=2.001*np.pi*a
            val=np.trapezoid(arc/np.maximum(eta,abs(h+2*z)),x=z)/(4*np.pi)
            assert val<=2.01*a*L
            worst.append([np.max(arc)/(2*np.pi*a),val/(2*a*L)])
    print('local cap R',R,'arc and weighted integral ratios',np.max(worst,axis=0))

def trial(q,r,name):
    q=np.array(q)
    q=np.r_[q,-q]
    M=len(q); R=M; L=np.log(100.*R)
    a=rng.uniform(.1,1.,len(q)//2)
    a=np.r_[a,a];a/=a.sum()
    nz=norm(q,axis=1)
    d=1.e-6/R**2
    rows=np.floor(q/d).astype(np.int64)
    C={}
    for i,key in enumerate(rows):
        key=tuple(key)
        if key not in C: C[key]=[[],a[np.all(abs(rows-key)<=1,axis=1)].sum()]
        if nz[i]>=1./R:C[key][0].append(i)
    assert sum(v[1] for v in C.values())<27.0001
    i,j=np.triu_indices(M)
    s=q[i]+q[j]; ns=norm(s,axis=1)
    use=ns>0
    i,j,s,ns=i[use],j[use],s[use],ns[use]
    coeff=np.where(i!=j,2.,1.)*a[i]*a[j]
    dot=np.abs((unit(q)[i]*unit(q)[j]).sum(axis=1))
    # Both a very small and a nearly diameter transfer can be present.
    large=ns<=d
    near=np.where(nz[i]<=nz[j],i,j)
    ni=20000; n=unit(rng.normal(size=(ni,3)))
    sample=[]
    for aN in np.array_split(n,40):
        d1=abs(nz+2*r*aN@unit(q).T)
        y=aN@unit(s).T
        d2=abs(ns+2*r*y)
        z=np.sqrt(np.maximum(0.,1-y*y))
        assert np.max(dot/(d2+z+d1[:,near]))<=10.
        G=np.min(d1,axis=1)>=.01/R
        G&=np.min(d2,axis=1)>=.01/R**2
        H1=(a/d1).sum(axis=1)
        G&=H1<=20*L
        for ids,b in C.values():
            if ids:G&=d1[:,ids[0]]>=b/1.e4
        if np.any(G):
            for ids,b in C.values():
                if ids: assert d1[G][:,ids].min()>=b/2.e4
        # Scalar second order, tensor second order, slow primitive.
        H2=np.sum(coeff*dot/d2/d1[:,i]/d1[:,j],axis=1)
        # The zero terms can be evaluated exactly using the common sign pairs.
        H2+=np.sum(a[:M//2]**2/d1[:,:M//2]/d1[:,M//2:],axis=1)/r
        H3=np.sum(coeff*(1+1/d1[:,i]+1/d1[:,j])/d2,axis=1)
        H4=np.sum(coeff[large]*(nz[i[large]]/d1[:,i[large]]+
            nz[j[large]]/d1[:,j[large]])/d2[:,large],axis=1)
        near_sum=np.sum(coeff*z/d2/d1[:,i]/d1[:,j],axis=1)
        sample.append(np.c_[G,H1/L,H2/(R*L**3),H3/(R*L),H4/L,near_sum/(R*L**3)])
    sample=np.vstack(sample)
    ok=sample[:,0]>0
    scaled=sample[ok,1:]
    print(name,'M',M,'selected %.5g'%ok.mean(),'mean scaled',scaled.mean(axis=0),
          'max scaled',scaled.max(axis=0))
    assert ok.mean()>.7 and np.max(scaled.mean(axis=0))<200.
    assert (np.max(scaled,axis=1)<10.).any()

def tangency():
    n0=np.array([0.,0.,1.]); ratios=[]
    for h in (0.,1.e-8,1.e-4,.01):
        for R in [1.e-7,.07,1.,2.]:
            q=np.array([R,0.,0.5*R*R])
            s=(2+h)*n0
            a=unit(-n0+np.sqrt(1.e-13+h)*rng.normal(size=(1000,3)))
            v=unit(q)
            t=unit(s-q)
            m=q if norm(q)<norm(s-q) else s-q
            costs=abs(norm(s)+2*a@n0)+norm(np.cross(a,n0),axis=1)+abs(norm(m)+2*a@unit(m))
            assert abs(v@t)<=10*np.min(costs)+1.e-13
            ratios.append(abs(v@t)/np.min(costs))
    print('tangency dot bound ratio without numerical factor %.5g'%max(ratios))

if __name__=='__main__':
    for M in (6,24,90): localized(M)
    e=1.e-10
    trial([[1.,.3,.1],[1.+e,.3+e,.1],[1.,.3,.1+e],[.4,.7,.3],
           [.4-2*e,.7,.3+e],[.2,.3,.18],[.2+e,.3,.18]],1.,'clusters')
    trial(unit(rng.normal(size=(8,3)))*1.e-12,.708,'tiny')
    trial([[1.,0.,1.],[-1.,0.,1.],[0.,1.,1.],[0.,-1.,1.],
           [.013,0.,.013**2/2],[-.013,0.,2-.013**2/2],[0.,0.,1.]],1.,'diameter')
    trial(1.e-10*unit(rng.normal(size=(9,3)))+np.array([.98,.1,.3]),1.22,'single cluster')
    tangency()
    print('PASS')
