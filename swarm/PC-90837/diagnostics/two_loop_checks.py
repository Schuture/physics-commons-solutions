"""Dimension-two coefficients. Compare raw Gaussian moments with local reductions."""
import numpy as np
from itertools import permutations
from functools import lru_cache
from math import pi,log
def green(n):
    a=4*np.sin(pi*np.arange(n)/n)**2
    d=a[:,None]+a
    d[0,0]=np.inf
    return np.fft.ifft2(1/d).real
def dif(x,i):
    return np.roll(x,1 if i%2 else -1,i//2)-x
def lap(x):
    return -sum(dif(x,i) for i in range(4))
def coeff(n,show=False):
    G=green(n); v=n*n; g=G[0,0]
    J=[dif(G,i) for i in range(4)]
    P=sum(a*a for a in J)
    j0=(P**2).sum()
    j1=sum(((a*dif(b,i))**2).sum() for i,a in enumerate(J) for b in J)
    c1=v/8-.25+.125/v-g
    c2=v*(j0/8+j1/16+1/64)-.5*g*g-.25*g+.25/v*g-3/64+3/(64*v)-1/(64*v**2)
    if show:
        M=(G**2).mean()
        r=.5*(1-1/v)
        c=g-r/2
        T1=(lap(G**2)**2).sum()
        T2=4*(G**2*lap(G**2)).sum()-sum((G*(G+a)*lap(G*(G+a))).sum() for a in J)
        W=sum((G*a*lap(G*a)).sum() for a in J)
        err=[(G*P).sum()-(g*g-M),T1-(4*g*g*(1-1/v)-4*g*r*r+j0),
             T2-(8*r*g*g-2*r*r*g-2*(g*g-M)/v-W),W-(2*r*(g*g+c*c)+j0/2-j1/4)]
        print("Green reductions",n,max(abs(z) for z in err))
        assert max(abs(z) for z in err)<1.e-12
    return np.array([c1,c2])
def raw(n):
    G=green(n); v=n*n
    loc=np.indices((n,n)).reshape(2,-1).T
    dist=loc[:,None,:]-loc[None,:,:]
    C=G[dist[:,:,0],dist[:,:,1]]
    ids=np.arange(v).reshape(n,n)
    ends=[(i,j) for x in [np.roll(ids,-1,axis=0),np.roll(ids,-1,axis=1)]
          for i,j in zip(ids.flatten(),x.flatten())]
    @lru_cache(None)
    def mom(lst):
        # |z|^2 for two independent colors has the moments of a complex Gaussian.
        return (2**len(lst))*sum(np.prod([C[i,j] for i,j in zip(lst,p)]) for p in permutations(lst))
    def add(d,seq,x):
        seq=tuple(sorted(seq)); d[seq]=d.get(seq,0.)+x
    h={};k={}
    for x in range(v):
        add(h,(x,),.5*(1.-2./v))
        add(k,(x,x),.25*(1.-1./v))
        for y in range(v):
            add(k,(x,y),-.25/v**2)
    for x,y in ends:
        for i,sg in [(x,1),(y,-1)]:
            for j,sh in [(x,1),(y,-1)]:
                add(h,(i,j),-sg*sh/8)
                for z in [x,y]:
                    add(k,(i,j,z),-sg*sh/16)
    c1=sum(x*mom(a) for a,x in h.items())
    c2=sum(x*mom(a) for a,x in k.items())+.5*(
        sum(x*y*mom(tuple(sorted(a+b))) for a,x in h.items() for b,y in h.items())-c1**2)
    return np.array([c1,c2])
if __name__=='__main__':
    for n in (3,4,5):
        c=coeff(n,True)
        a=raw(n)
        print("n",n,"reduced",c,"raw",a,"max abs discrepancy",np.max(abs(a-c)))
        assert np.max(abs(a-c))<3e-11
    first=coeff(4)
    last=None
    target=-3/(4*pi*pi)
    for h in range(2,10):
        n=2**h
        second=coeff(2*n)
        a,b=4*first-second
        combo=b+a*a/6.
        if last is not None:
            obs=(combo-last)/log(2)
            print("n",n,"combination",combo,"slope",obs,"error",abs(obs-target))
            assert abs(obs-target)<8*log(n)/n**2
        last=combo
        first=second
