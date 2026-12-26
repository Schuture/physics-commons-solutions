#!/usr/bin/env python3
"""Two graph scales, opposite-cap edges, detuning and power budgets."""
import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[v]='1'
import numpy as np
from scipy.linalg import eigvalsh,svdvals,norm,eigh,block_diag
from math import pi
rng=np.random.default_rng(112658)
stats={}
def test(key,x,y=1.):
    assert x<=y*(1+3e-9)+1e-25,(key,x,y)
    a,b=stats.get(key,(0,0))
    stats[key]=(a+1,max(b,x/y if y else 0))
def graph():
    # g is the good block, b the rest. The low window uses width u.
    p=22
    q=18
    n=p+q
    total=0
    for j in range(1000):
        u=10.**rng.uniform(-9,-2)
        w=10.**rng.uniform(np.log10(u),0.)
        good=rng.normal(size=p)*u*(1+2*rng.random())
        bad=rng.normal(size=q)*w
        if j%2:
            good[:p//2]*=w/u
        d=np.abs(np.r_[good,bad])+np.r_[np.full(p,u),np.full(q,w)]
        r=min(p//2,rng.integers(12))
        # norm part plus rank part, small good-other norm
        A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        A=A+A.conj().T
        A/=128*norm(A,2)
        A[:p,p:]*=np.sqrt(u/w)
        A[p:,:p]*=np.sqrt(u/w)
        z=rng.normal(size=(n,r))
        big=z@z.T
        V=np.sqrt(d[:,None]*d[None,:])*(A+big)
        x=abs(eigvalsh(np.diag(np.r_[good,bad])+V))
        lo=np.sum(abs(good)<u)
        total+=int(lo>r)
        test('local count from one group',lo,np.sum(x<4*u)+r)
        # ideal estimates on graph slopes
        test('first row of weighted small part',norm(A[:p,:p],2)+norm(A[:p,p:],2)*np.sqrt(w/u),1/64)
        test('second row of weighted small part',norm(A[p:,p:],2)+norm(A[p:,:p],2)*np.sqrt(u/w),1/64)
        # Cross scale singular extraction, using contractions as t grows
        d1=np.abs(np.r_[good,bad])+u
        J=V/np.sqrt(d1[:,None]*d1[None,:])
        K=V/np.sqrt(d[:,None]*d[None,:])
        sig=svdvals(K[:p,p:])
        a=svdvals(J[:p,p:])
        test('asymmetric contraction',np.max(sig-a),1e-8)
        threshold=1/128*np.sqrt(u/w)
        test('squared penalty for small cross threshold',np.sum(sig>threshold),128.**2*(w/u)*np.sum(a**2))
    print('nonzero predicted inequalities',total)
def caps():
    # The random radius is measured in Euclidean chord length.
    M=40000
    u=np.array([0.,0.,1.])
    for H in [.6,.01,2.**(-12),2.**(-19)]:
        radius=rng.uniform(H/256,H/128,M)
        x=rng.normal(size=(M,2))
        x=x/norm(x,axis=1)[:,None]*rng.uniform(0,H/128,M)[:,None]
        d=np.sqrt(1-(x*x).sum(1))
        w=np.c_[x,d]
        y=rng.normal(size=(M,2))
        y=y/norm(y,axis=1)[:,None]*rng.uniform(0,H/128,M)[:,None]
        dd=np.sqrt(1-(y*y).sum(1))
        v=np.c_[y,-dd]
        test('cap projection',np.max(abs(norm(w-u,axis=1)-norm(x,axis=1))),H/2**20)
        D=norm(w-v-2*u,axis=1)
        test('local chord versus 2n',np.max(D),H/16)
        for l in [7,10,14,18]:
            f=2.**(-l)*H
            # separation from opposite cap imposes radius condition
            direction=rng.normal(size=(M,3))
            direction/=norm(direction,axis=1)[:,None]
            v=-w+direction*f
            v/=norm(v,axis=1)[:,None]
            ok=(norm(w-u,axis=1)<radius)&(norm(v+u,axis=1)>=radius)
            test('opposite edge area probability',ok.mean(),1024*f/H)
            if np.any(ok):
                test('opposite edge necessary condition',np.max(abs(norm(w-u,axis=1)[ok]-radius[ok])),3*f)
        test('surface cap area',np.max(abs(pi*radius**2-pi*radius**2*(1-radius**2/4))),pi*(H/128)**4)
def powers():
    n=40000
    e=2.**rng.uniform(-200,-12,n)
    H=e**rng.uniform(0,1/39,n)
    t=e**(12/7)*H**(-13/7)
    T=(H*t)**(5/6)
    test('bad weight above good',np.max(t/T))
    test('bad weight smaller than e',np.max(T/e))
    test('fine comparison scale',np.max(np.sqrt(T)/H))
    test('bad denominator budget',np.max(e**2*T**(-.2)/t/H**2))
    test('cross penalty budget',np.max(e**2*T/t/t/H**3))
    test('bad same-sign penalty budget',np.max(e**2/t/H**3))
    test('bad cutoff increment',np.max(T**.4/H))
    phi=T**(.4)
    test('weighted angular bottom squared',np.max(e**2*phi**2/T/t/H**2))
    test('weighted angular first cost',np.max(e**2/np.sqrt(phi)/t/H**2))
    beta=2.**rng.uniform(np.log2(t),0)
    test('square root gain in opposite edge',np.max((np.sqrt(np.minimum(1,beta/H))/np.sqrt(beta))*np.sqrt(H)))
    cost=np.minimum(e**(-1/3), (t*H**2/e**2))
    test('local anti term budget',np.max(e**2*cost/t/H**2))
    test('tail small term',np.max((e/np.sqrt(t))/np.sqrt(t/T)))
if __name__=='__main__':
    graph()
    caps()
    powers()
    for k,(n,v) in sorted(stats.items()):
        print(f'{k:45s} n={n:5d} max ratio {v:.8g}')
    print('PASS')
