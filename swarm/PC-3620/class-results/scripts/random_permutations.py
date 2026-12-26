"""Checks of binary polynomial approximation, fresh indices and signed sums."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from itertools import product,permutations
from math import comb
import numpy as np
from numpy.linalg import norm,det
from scipy.special import bdtr
from sphere_average import unit
rng=np.random.default_rng(886262)
def approx():
    for m in [2,3,4]:
        s=np.cos(np.arange(13)*2*np.pi/13)
        S=0
        for j in range(m):
            size=[1]*m;size[j]=len(s)
            S=S+s.reshape(size)
        # A small-degree binomial smoothed sign. Verify the influence and symmetry.
        B=1-2*bdtr(2,5,(S/m+1)/2)
        C=np.fft.fftn(B)/13**m
        h=np.zeros_like(S); err=0
        for j in range(m):
            mask=np.arange(13)!=0
            size=[1]*m;size[j]=13
            h+=mask.reshape(size)
            err+=np.mean((B-B.mean(axis=j,keepdims=True))**2)
            assert norm(C-np.take(C,(-np.arange(13))%13,axis=j))<1.e-11
            assert np.mean(abs(np.sign(S)-B)**2)<=4*np.mean(abs(S)<=.3)+4*m**4/(25*.3**4)
            assert norm(C-np.swapaxes(C,j,0))<1.e-11
        assert abs(err-np.sum(h*abs(C)**2))<1.e-11
        print('phase count',m,'binomial influence %.7f vs sqrt m %.5f'%(err,np.sqrt(m)))
    for N in [31,301,3001]:
        x=np.linspace(-1.,1.,2001)
        B=1-2*bdtr((N-1)//2,N,(1+x)/2)
        u=N**(-.25)
        err=max(abs(B[abs(x)>=u]-np.sign(x[abs(x)>=u])))
        assert err<2/(N*u*u)
        print('degree',N,'max away from origin %.6g bound %.6g'%(err,2/(N*u*u)))
    x=np.linspace(-1,1,10000)
    for r in [.001,.01,.1]:
        v=(np.arccos(np.maximum(-1,x-r))-np.arccos(np.minimum(1.,x+r)))/np.pi
        assert max(v)<3*np.sqrt(r)
def fresh():
    m=8
    # A false variant would assume just an unconditional bound.
    masks=np.array(list(permutations(range(m),3)))
    directions=np.array(list(product([0,1],repeat=m)))
    base=(8*(directions[:,masks].sum(axis=2)==3)).mean(axis=1)
    first=np.mean(base**2)/np.mean(base)
    failed_bound=2+8/comb(m,3)
    assert first>failed_bound
    print('refuted unconditional variant %.6f > %.6f'%(first,failed_bound))
    # Exact average on three-point random laws. Conditional cost with no new index
    # can be very large compared with other assignments.
    for s in range(1,4):
        dirs=np.array(list(product([0,1,2],repeat=m)))
        masks=np.array(list(permutations(range(m),s)))
        Y=3*(dirs[:,masks].sum(axis=2)%3==0)
        X=Y.mean(axis=1)
        assert abs(np.mean(X)-1)<1.e-12
        for r in [1,2,3]:
            k=min(m,r*s)
            old=(masks<k).all(axis=1)
            dead=old.mean()
            assert abs(dead-comb(k,s)/comb(m,s))<1.e-14
            assert dead<=(k/m)**s+1.e-12
            value=np.mean(X**(r+1))/np.mean(X**r)
            assert value<=1+3*dead
            print('fresh s %d r %d old %.5f ratio %.5f'%(s,r,dead,value))
    for p in [2,4,30,170]:
        m=200*p
        for s in range(2,m//(2*p)+1):
            assert (p*s/m)**s<=10*(p/m)**2
    # Weighting by the fraction of assignments, conditional on an unused index
    v=rng.random(33)
    choices=np.arange(len(v))
    for k in range(15):
        perm=rng.permutation(choices)
        assert v[perm[k:]].mean()<=2*v.mean()
def sums():
    for g in [1,3,5]:
        # g disjoint triples with independent directions and integral dilations
        V=[]
        while len(V)<g:
            q=unit(3)
            if abs(det(q))>.18:V.append(q)
        V=np.asarray(V)
        z=V*rng.integers(1,8,size=(g,3,1))
        Z=z.reshape(-1,3)
        N=45000
        X=rng.uniform(-.25,.25,size=(N,3))
        factors=abs(np.cos(X@Z.T)).reshape(N,g,3).prod(axis=2)
        prod=factors.prod(axis=1).mean()
        pnorm=(factors**g).mean(axis=0)
        assert prod<=np.prod(pnorm)**(1/g)+1.e-13
        # Integral of |cos|^g on a period
        integral=np.mean(abs(np.cos(np.linspace(0,np.pi,8001)))**g)
        assert integral<1.5/np.sqrt(g)
        a=np.array(list(product([-1.,1.],repeat=3*g)))@Z
        r=norm(a,axis=1)
        y=np.prod(np.sinc(a/(8*np.pi))**2,axis=1)
        assert min(y[r<=5],default=1.)>.45
        assert np.mean(r<=5)<=2.3*np.mean(y)
        w=(1-abs(X)*4).prod(axis=1)
        signed=np.mean(w*np.cos(X@Z.T).prod(axis=1))*8
        assert abs(signed-y.mean())<.025
        print('triples %d prob %.5f kernel %.5f integral %.5f Holder %.5f'%(g,np.mean(r<=5),np.mean(y),signed,np.prod(pnorm)**(1/g)))
    for n in [150,450,1350]:
        q=unit(n).reshape(-1,3,3)
        good=abs(det(q))>.01
        assert np.mean(good)>.7
        print('random triples %d proportion %.5f'%(len(good),np.mean(good)))
    for N in [20,100,500]:
        # Conditional success with probability at least 1/2
        pg=sum(comb(N,i) for i in range((N+3)//4))*2.**(-N)
        bound=(2**.25*.75)**N
        assert pg<=bound
        print('trial count %d lower tail %.3g upper %.3g'%(N,pg,bound))
if __name__=='__main__':
    approx();fresh();sums();print('PASS')
