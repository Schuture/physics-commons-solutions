"""Finite consistency tests of cyclic Gaussian pairings and causal bounds.

The multiplicity test uses exact integers for the stated finite set.
It is not the all-orders argument.
"""
from math import comb, lcm, pi
from collections import defaultdict
from itertools import product
import numpy as np
from graph import close
rng=np.random.default_rng(26122690659)

def decorated(left,ext,stack=(),tag=1):
    # 0 = c, <0 prescribed, >0 twice for an internal pairing
    if left==0:
        if not ext and not stack:yield ()
        return
    rem=left-len(ext)-len(stack)
    if rem>=2:
        for w in decorated(left-2,ext,stack,tag):
            yield (0,)+w
        for w in decorated(left-1,ext,stack+(tag,),tag+1):
            yield (tag,)+w
    for x in ext:
        for w in decorated(left-1,ext-{x},stack,tag):
            yield (x,)+w
    for x in stack:
        for w in decorated(left-1,ext,tuple(y for y in stack if y!=x),tag):
            yield (x,)+w

def orbit(w):
    n=len(w)
    a=tuple(i for i,x in enumerate(w) if x>0 and w[(i+1)%n]==x)
    b={(i+1)%n for i in a}
    v=tuple(0 if i in a else x for i,x in enumerate(w) if i not in b)
    k=len(v)
    # positive letters mapped to the distance to the other end around the circle
    key=tuple(x if x<=0 else (v[i+1:]+v[:i]).index(x)+1 for i,x in enumerate(v))
    rep=min(key[i:]+key[:i] for i in range(k))
    return rep,len(a)

def multiplicities():
    for deg in (4,6,8,10,12):
        for k in (0,2,4):
            z=defaultdict(lambda:defaultdict(int))
            tot=0
            u=lcm(*range(1,deg+1))
            for w in decorated(deg,set(range(-k,0))):
                n=len(w)
                rep,j=orbit(w)
                sign=(-1)**(n+1+(n-w.count(0))//2)
                z[rep][j]+=sign*(u//n)
                tot+=1
            for rep,counts in z.items():
                m=rep.count(0)
                a=counts[0]
                assert a!=0
                for j in range(m+1):
                    assert counts[j]==a*comb(m,j),(deg,k,rep,counts,j)
                assert len(counts)==m+1
            print("degree, labels, words, reduced orbits",deg,k,tot,len(z),flush=True)
def retarded():
    # check T5.1 all-high bound for a loop at fixed frequency transfers
    # and for the open three-edge contraction at fixed fermionic label
    for n in (12,24,48,96):
        dt=.125
        beta=n*dt
        modes=np.exp(1j*pi*(2*np.arange(n)+1)/n)
        j=np.arange(n)
        worst=0.
        for _ in range(200):
            p=rng.uniform(1.2,6,size=4)
            a=1-dt*p
            G=dt/(modes[None,:]-a[:,None])
            shift=rng.integers(n,size=4)
            bare=abs(np.prod([np.roll(G[i],shift[i]) for i in range(4)],axis=0).sum()/beta)
            u=rng.integers(n)
            openword=abs((np.outer(G[0],G[2])*G[1,(j[:,None]+j[None,:]-u)%n]).sum()/beta**2)
            # absolute geometric estimates by keeping half the decay
            decay=max(a)
            z=dt/(1-np.sqrt(decay))
            assert bare<=decay**((n-4)/2)*z**4/dt+1.e-12
            assert openword<=decay**((n-3)/2)*z**3/dt**2+1.e-12
            worst=max(worst,bare,openword)
        print("high time test slices, largest measured value",n,worst)
def blocks():
    # moment of a normalized Wick tensor: conditioning on its sum
    for n in (2,3,4):
        N=4
        x=rng.normal(size=N)
        X=x[:,None]*x[None,:]-np.eye(N)
        if n==2:target=X
        elif n==3:
            target=np.einsum('ij,k->ijk',X,x)
            for p in ('ij,k->ikj','ij,k->kij'):
                target-=np.einsum(p,np.eye(N),x)
        else:
            target=np.einsum('ij,kl->ijkl',X,X)
            for p in ('ij,k,l->ikjl','ij,k,l->iklj','ij,k,l->kijl','ij,k,l->kilj'):
                target-=np.einsum(p,np.eye(N),x,x)
            target+=np.einsum('ij,kl->ikjl',np.eye(N),np.eye(N))
            target+=np.einsum('ij,kl->iklj',np.eye(N),np.eye(N))
        # Wick rule for conditional residuals, small dimensions
        from itertools import combinations
        total=np.zeros_like(target)
        for idx in product(range(N),repeat=n):
            means=x[np.array(idx)]/np.sqrt(n)
            v=np.prod(means)
            for i,j in combinations(range(n),2):
                if idx[i]==idx[j]:v-=np.prod(np.delete(means,[i,j]))/n
            if n==4:
                for i in (1,2,3):
                    other=[j for j in range(1,4) if i!=j]
                    if idx[0]==idx[i] and idx[other[0]]==idx[other[1]]:v+=1/n**2
            total[idx]=v*n**(n/2)
        close(total,target)
    print("conditioning tests, Wick orders 2-4 passed")
if __name__=="__main__":
    retarded();blocks();multiplicities()

