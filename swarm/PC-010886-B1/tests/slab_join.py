"""Integer and rational checks for the convolution through a transverse slab."""
from fractions import Fraction as Q
from itertools import product
from random import Random

def decrements(a,b,c,d):
    # From (a,b), a>=b>=0, reach the ordered target (c,d).
    if b>=d:
        for i in range(b-d):
            assert b>=1
            b-=1
    else:
        for i in range(d-b):
            assert a-b>1
            a-=1
            b+=1
    assert a>=c
    while a>c:a-=1
    assert (a,b)==(c,d)

def slab(n,lambda0):
    # Transfer matrix T(s,t)=2^number of agreeing axial bonds,
    # with intra-plane weight 2 per agreeing nearest pair.
    configs=list(product((-1,1),repeat=4))
    E=((0,1),(1,2),(2,3),(3,0))
    h=[2**sum(x[i]==x[j] for i,j in E) for x in configs]
    T=[[2**sum(u==v for u,v in zip(x,y))*w for y,w in zip(configs,h)] for x in configs]
    def row(u,v):
        v1,j=v;u1,i=u
        D=h
        for k in range(n+1):
            if k==u1:D=[z*x[i] for z,x in zip(D,configs)]
            if k==v1:D=[z*x[j] for z,x in zip(D,configs)]
            if k!=n:D=[sum(z*t[r] for z,t in zip(D,T)) for r in range(16)]
        return sum(D)
    P=list(product(range(n//2-lambda0,n//2+lambda0+1),range(4)))
    H=[[row(i,j) for j in P] for i in P]
    U=max(map(sum,H))
    r=Q(10**9)
    for u,v in product(range(4),repeat=2):
        i,j=(0,u),(n,v)
        A=[row(i,p) for p in P]
        B=[row(j,p) for p in P]
        W=sum(x*y for x,y in zip(A,B))
        M=sum(x*y*z for x,l in zip(A,H) for y,z in zip(l,B))
        G=row(i,j)
        assert W*W<=2*G*M
        assert 2*U*G*max(A)>=len(P)*min(A)**2*min(B)
        assert 2*U*G*max(A)*max(B)>=len(P)*min(A)**2*min(B)**2
        r=min(r,Q(2*U*G*max(A)*max(B),len(P)*min(A)**2*min(B)**2))
    print('layers, half width, smallest slack ratio',n+1,lambda0,round(float(r),5))

if __name__=='__main__':
    for a in range(1,41):
        for b in range(a+1):
            for c in range(a//5+1):
                for d in range(c+1):
                    decrements(a,b,c,d)
    print('transverse decrements passed')
    rng=Random(332300)
    for _ in range(3000):
        # Rational tests of the stopping rule for k.
        R=rng.randint(8,1024)
        n=rng.randint(10**4*R,10**9*R)
        u=rng.randint(0,n//10000)
        delta=Q(1,4)
        M=max(1,Q(16*u*u,delta**2*n*R))
        k=1
        while k<M:k*=2
        m=Q(n,k)
        assert m>=64*R and k<2*M
        assert Q(u*u,k*k)<=delta**2*m*R/16
        assert k<=2+32*Q(u*u,delta**2*n*R)
    print('length, displacement and segment costs passed')
    for n,h in ((4,0),(6,1)):slab(n,h)
