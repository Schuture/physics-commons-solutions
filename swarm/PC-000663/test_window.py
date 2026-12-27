"""Small periodic tests of the fixed-window tilt, tile resampling and anchored costs."""
import numpy as np
from math import exp
from itertools import permutations, product
from collections import Counter
from numpy.linalg import norm

def experiment(n,b):
    # A single periodic event: every spin is +. Its avoidance is exact rejection.
    masks=Counter()
    for p in permutations(range(n)):
        t=tuple(i for i in range(n)
                if p[i]==min(p[(i+j)%n] for j in range(1-b,b)))
        masks[t]+=1
    keys=tuple(masks)
    weights=np.array([masks[k] for k in keys],float)
    weights/=weights.sum()
    prob=1/(2*b-1)
    for j in range(n):
        assert abs(sum(w for k,w in zip(keys,weights) if j in k)-prob)<1e-12
    rows=np.array(list(product([-1.,1.],repeat=n)))
    shapes=[(0,)+tuple(i+1 for i,t in enumerate(x) if t)
            for x in product([0,1],repeat=b-1)]
    T=np.array([[np.prod(rows[:,[(j+i)%n for i in a]],axis=1) for a in shapes]
                for j in range(n)])
    Y=2**b
    def run(u):
        p=1+np.einsum('ijk,j->ik',T,u)
        assert np.max(abs(p-1))<.5
        P=np.array([np.prod(p[list(k)],axis=0)/len(rows) for k in keys])
        assert np.max(abs(P.sum(axis=1)-1.))<1e-12
        Q=P.copy()
        Q[:,-1]=0
        Q/=Q.sum(axis=1)[:,None]
        q=weights@Q
        x=weights@P
        # Check lifted rejection bound given any fixed consecutive block of b.
        cond=P[:,-1]*Y/(1.-.5)**b
        assert np.all(P[:,-1]/P[:,rows[:,:b].sum(axis=1)==b].sum(axis=1)<=cond+1e-15)
        assert np.max(abs(q-x)) <= weights@P[:,-1]+1e-13
        return T[0]@q,T[0]@x,q,weights@P[:,-1]
    m=len(shapes)
    eps=1e-5
    J=np.array([(run(u)[1]-run(-u)[1])/(2*eps) for u in eps*np.eye(m)])
    assert norm(J-prob*np.eye(m),np.inf)<1e-9
    u=np.zeros(m)
    for a in range(100):
        out,init,q,redraw=run(u)
        assert np.max(abs(init-prob*u)) < (1+norm(u,1))*norm(u,1)**2+1e-13
        if norm(out,np.inf)<2e-14:
            break
        u-=out/prob
    assert a<99
    for j in range(n):
        for t in product([-1,1],repeat=b):
            mask=np.all(rows[:,[(j+i)%n for i in range(b)]]==t,axis=1)
            assert abs(q[mask].sum()-1/Y)<1e-12
    assert q[-1]==0 and norm(u,1)<25*redraw
    print("n b",n,b,"tilings",len(keys),"iterations",a,"max tilt",round(max(abs(u)),8),
          "rejection",round(redraw,8),"max moment",f"{max(abs(out)):.2g}")

def margins():
    K=100
    for b in (1,3,40,10000):
        lists=6*(1+b)
        alpha=1/(19*(1+b))
        a=1e-8/(1+b)
        assert 3*lists*alpha<1 and alpha/2-6*K*a>alpha/3
        rho=min(1e-6,.001/(b+1))
        for n in range(1,9):
            # Product over possible child starts, cost paid on the original interval.
            s=sum((n+q+4*b)*rho*exp(-50*q) for q in range(1,101))
            assert 20*n-90*n+s <= -50*n
            assert 1+2*b <= (2*b+1)*n
        assert 1/(2*b-1)>0
    print("anchored moment, priority and tree budget margins passed")

experiment(7,2)
experiment(8,3)
margins()
