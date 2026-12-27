#!/usr/bin/env python3
"""Nested successful partitions, labels and the product starting estimate."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from numpy.linalg import norm
from math import exp,pi,log
from scipy.linalg import expm
from itertools import permutations
from verify_hierarchy import configs,unitary,eigen,tensor
from verify_encoder import basis
from verify_sensitivity import minsep
rng=np.random.default_rng(443944)

def tree():
    worst=np.zeros(5)
    hist=[]
    for _ in range(150):
        n=151
        scales=[2**i for i in range(10)]
        tags=rng.uniform(0.,1.,n-1)
        partition=[]
        obligations=[]
        for r in scales:
            pos=[-1]+list(np.where(tags<=r**(-.65))[0])+[n-1]
            pieces=[(x+1,y+1) for x,y in zip(pos,pos[1:])]
            fail=np.zeros(n,dtype=int)
            for a,b in pieces:
                if b-a>r or (r<scales[-1] and rng.random()<.24*exp(-r**.42)):
                    fail[a:b]=1
            obligations.append(fail)
            partition.append([p for p in pieces for i in range(*p)])
        starts=np.zeros(n,dtype=int)
        for u,row in enumerate(obligations):
            starts[row>0]=u+1
        selected={partition[u][x] for x,u in enumerate(starts)}
        maximal=[(i,j) for i,j in selected if not any(a<=i and j<=b and (i,j)!=(a,b)
                                                      for a,b in selected)]
        hist.append(len(maximal))
        counts=np.zeros(n)
        for a,b in maximal:
            counts[a:b]+=1
            idx=max(starts[x] for x in range(a,b) if partition[starts[x]][x]==(a,b))
            r=scales[idx]
            worst[0]=max(worst[0],(b-a)/r)
            for u in range(idx,len(scales)):
                worst[1]=max(worst[1],max(obligations[u][a:b]))
            for u,l in enumerate(scales):
                if idx>u:
                    # Another site with a later requirement covers every site in this interval
                    assert any(a<=x<b and starts[x]>u and scales[starts[x]]>=b-a
                               for x in range(a,b))
                if l>=r:
                    worst[2]=max(worst[2],max(max(i-a,b-j) for i,j in [partition[u][a]]))
        worst[3]=max(worst[3],max(abs(counts-1)))
        for u,l in enumerate(scales):
            worst[4]=max(worst[4],sum(starts>u)/max(1,sum(np.sum(o) for o in obligations[u:])))
    print("sampled maximal counts",min(hist),max(hist),"length, failure, nesting, disjointness and site-count ratios",worst)
    assert max(worst)<=1 and max(worst[1:4])==0

def labels():
    worst=np.zeros(6)
    for n in (1,2,3):
        d=2**n
        s=configs(n)
        for itr in range(8):
            g=rng.uniform(.035,.76,n)
            j=rng.uniform(-.31,.30,n-1)
            h=rng.uniform(-pi,pi,n)
            v,U=eigen(unitary(h,j,g))
            D=(abs(U)**2).T@s
            ix=list(range(n+1))
            M=np.c_[np.ones(n+1),D[ix]]
            rids=np.where((s<0).sum(axis=1)<=1)[0]
            ranks=np.argsort([0 if np.all(s[i]>0) else 1+np.argmin(s[i]) for i in rids])
            rids=rids[ranks]
            Z=s.copy()
            unused=sorted(set(range(d))-set(rids))
            Z[n+1:]=s[unused]
            choices=[]
            for perm in permutations(range(n+1)):
                Z[list(perm)]=s[rids]
                score=np.mean(Z*D,axis=0)
                choices.append((np.prod(abs(score)),Z*np.sign(score)))
            a,T=max(choices,key=lambda x:x[0])
            turn=np.mean(T*D,axis=0)
            worst[0]=max(worst[0],a/min(turn))
            assert len(set(map(tuple,T)))==d
            # Additional spectator then small joining rotation
            b=basis(2*d)
            delta=1.e-5*min(turn)
            W=expm(1j*delta*(b+b.conj().T)/2)
            before=np.kron(U,np.eye(2))
            after=W@before
            corr=np.kron(T,np.ones((2,1)))
            physical=np.kron(s,np.ones((2,1)))
            turns=np.mean(corr*((abs(after)**2).T@physical),axis=0)
            worst[1]=max(worst[1],max(abs(turns-turn))/(2*delta))
            worst[2]=max(worst[2],max(turn*.5/turns))
            # The single-spin product derivative and finite gap when bonds are small.
            v,P=eigen(unitary(h,j*0,g))
            vels=(abs(P)**2).T@s
            exact=np.cos(g)*abs(np.sin(h))/np.sqrt(1-(np.cos(g)*np.cos(h))**2)
            worst[3]=max(worst[3],np.max(np.abs(abs(vels)-exact)))
            lg=4.e-7
            z,Q=eigen(unitary(h,j*lg,g))
            worst[4]=max(worst[4],(minsep(v)-minsep(z))/(2*n*lg))
            worst[5]=max(worst[5],np.max(np.abs(abs((abs(Q)**2).T@s)-exact))*minsep(v)/(6*n*lg))
    print("overlap, spectator perturbation, positive limit, product velocity error,"
          " spacing and small-bond ratios",worst)
    assert worst[3]<1.e-9 and max(worst)<1.0001

def estimates():
    worst=np.zeros(4)
    chi=1.52
    k1=1.8
    eta=.76
    for t in [1.e18,1.e22,1.e32,1.e58]:
        logR=t**eta
        worst[0]=max(worst[0],logR/(.0004*t))
        worst[1]=max(worst[1],10*t/(logR**chi))
        worst[2]=max(worst[2],6*logR/(logR**k1))
        worst[3]=max(worst[3],logR/(t/500))
    print("absorbing the first-component count, scale errors, labeling tail and box ratios",worst)
    assert max(worst)<1

if __name__=="__main__":
    print("seed 443944")
    tree()
    labels()
    estimates()
