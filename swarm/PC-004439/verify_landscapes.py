#!/usr/bin/env python3
"""Finite checks for the probability proof in LANDSCAPES.md, not certification."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import log, log1p, exp, comb
from itertools import product
import numpy as np

seed=443909
rng=np.random.default_rng(seed)
K=100
eta=1/(4096*log(2+200*K))
def cost(n):
    return 1+eta*np.log(n)


def disjoint(n,left=0):
    yield ()
    for a in range(left,n):
        for b in range(a+1,n+1):
            for rest in disjoint(n,b):
                yield ((a,b),)+rest


def encoding(old,new,h):
    # Half-open integer intervals on [0,n). Break ties by ends first,
    # then starts, with old before new on a tie of the same kind.
    events=sorted((x,lr,f,i) for f,array in enumerate((old,new))
                  for i,(a,b) in enumerate(array) for x,lr in ((a,1),(b,0)))
    labels=tuple(f for x,lr,f,i in events)
    a=len(old); b=len(new)
    v=tuple(y-x for x,y in new)
    nonmax=tuple(y-x for i,(x,y) in enumerate(old) if i!=h)
    contained,partials,offs=[],[],[]
    maxlen=0
    for j,(x,y) in enumerate(new):
        offsets,partial=[],[]
        for i,(s,t) in enumerate(old):
            q=min(t,y)-max(s,x)
            if q<=0:
                continue
            if s<=x and y<=t:
                return None
            if x<=s and t<=y:
                offsets.append(s-x)
                if i==h:
                    maxlen=t-s
            else:
                partial.append(q)
        assert len(partial)<=2
        contained.append(len(offsets))
        partials.append(tuple(partial))
        offs.append(tuple(offsets))
    # In a connected intersection graph there is no break of the active count.
    active=0
    for x,lr,f,i in events[:-1]:
        active+=(2*lr-1)
        if active<=0:
            return None
    if events[0][0]!=0:
        return None
    # To encode equality at exceptional ties, explicitly mark tied events.
    tied=tuple(e[0]==f[0] for e,f in zip(events,events[1:]))
    return ((a,b,events[-1][0],labels,tied,h,v,nonmax,maxlen,tuple(partials),
              tuple(offs)),contained)


def exhaust(n):
    arrays=list(disjoint(n))[1:]
    seen={}
    cases=largest_inside=maxbin=0
    for old,new in product(arrays,arrays):
        if min(old[0][0],new[0][0])!=0 or max(old[-1][1],new[-1][1])!=n:
            continue
        code=encoding(old,new,0)
        if code is None:
            continue
        for h in range(len(old)):
            encoded,aa=encoding(old,new,h)
            if encoded[-3]>0:
                largest_inside+=1
            if encoded in seen:
                assert seen[encoded]==(old,new)
            seen[encoded]=old,new
            cases+=1
            for R in (1.,2.,4.,1.999):
                v=[y-x for x,y in new]
                lsum=sum(log(comb(vv,q)) for vv,q in zip(v,aa))
                ratio=exp(lsum-len(old)*log(R)-sum(v)/R)
                maxbin=max(maxbin,ratio)
    assert maxbin<=1
    print("connected overlay encodings on",n,"sites",cases,"old pivot contained",
          largest_inside,"binomial ratio",maxbin)


def test_cost():
    beta=.999
    W=np.zeros(7)
    for k in range(80):
        R=(1+beta)**k
        # random orders of many magnitudes
        u=np.ceil(R*.5*np.exp(rng.uniform(0,20,(1000,7))))
        v=np.ceil(R*np.exp(rng.uniform(0,20,(1000,5))))
        U=np.max(u,axis=1)
        N=R*rng.uniform(K-2,50*K,(1000,))
        psi=np.sum(cost(u),axis=1)-cost(U)
        w=np.sum(u,axis=1)+np.sum(v,axis=1)
        ratio=(cost(w)-cost(U)-np.sum(cost(v),axis=1))/psi
        z=np.sum(u,axis=1)+6*100*K*R
        ratio2=(cost(z)-cost(U))/psi
        ratio3=(cost(U+N)-cost(U))/cost(N)
        h=cost(R)*8*(1+k)*(1.5+k)/R
        bound=min(1.,1/np.sqrt(R))
        t=(cost(R)/R)
        ratio4=(t*np.minimum(u,R)/cost(u))
        a=u[:,0]
        ratio5=cost(a)*.5/cost(a*.5+1)
        W=np.maximum(W,[np.max(ratio),np.max(ratio2),np.max(ratio3),h,
                       np.max(ratio4),np.max(ratio5),bound])
    print("activation excess, fusion and bad-collar ratios, maximum cost/(tau R),"
          " Laplace ratio, scale ratio and inverse square-root bound",W)
    assert max(W[:3])<=1./1024 and W[4]<=1.000001 and W[5]<=1.


def laplace_check(n=6):
    # Independent witnesses for all singletons and adjacent pairs in a small box.
    spans=[(x,y) for x in range(n) for y in range(x+1,min(n,x+2)+1)]
    probs=np.array([exp(-8*cost(y-x)) for x,y in spans])
    for D in ({0,1,4,5},{0,1,2,3,4,5}):
        N=len(D)
        t=4*cost(N)/N
        moments=tail=0.
        for a in product((0,1),repeat=len(spans)):
            inds=[spans[i] for i,b in enumerate(a) if b]
            prob=np.prod(np.where(a,probs,1-probs))
            best=[0]*(n+1)
            for j in range(n):
                best[j+1]=max([best[j]]+[best[x]+len(set(range(x,y))&D)
                                      for x,y in inds if y==j+1])
            moments+=prob*np.exp(t*best[n])
            if best[n]>=N/2:
                tail+=prob
        rhs=exp(sum(p*np.expm1(t*len(set(range(x,y))&D))
                    for (x,y),p in zip(spans,probs)))
        print("E exp(t V), expansion upper bound, half-coverage, Markov",
              *(round(z,10) for z in (moments,rhs,tail,rhs*np.exp(-t*N/2))))
        assert moments<=rhs+1e-13 and tail<=rhs*np.exp(-t*N/2)


if __name__=="__main__":
    print("seed",seed)
    for n in (4,5,6,7):
        exhaust(n)
    test_cost()
    laplace_check()
