#!/usr/bin/env python3
"""Low-dimensional polarization tests for the degeneracy argument."""
from flint import ctx, fmpq as Q, arb as A
from radial import require
from multiplicity import rational_checks,constants
from itertools import product


def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b,c=1):return tuple(x+c*y for x,y in zip(a,b))
def norm(x):return dot(x,x)
def orth(x):return -x[1],x[0]
def scale(x,t):return tuple(t*y for y in x)


def circle(t):
    return ((1-t*t)/(1+t*t),2*t/(1+t*t))


def test():
    # A symmetric bilinear map with every nonzero contraction invertible.
    # Its restriction to the diagonal doubles the angle.
    def g(x,y):
        a,b=x
        c,d=y
        return (a*c-b*d,a*d+b*c)
    def action(v,x):
        a,b=x
        c,d=v
        return (a*c+b*d,a*d-b*c)
    points=list(map(circle,[Q(i,5) for i in range(-12,13)]))+[(Q(-1),Q(0))]
    n=0
    descents=0
    for x in points:
        z=g(x,x)
        y=orth(x)
        require(g(y,y)==scale(z,-1) and norm(g(x,y))==1)
        require(dot(z,g(x,y))==0 and action(z,x)==x)
        for w in points:
            require(norm(x)==norm(w)==1)
            require(norm(action(w,x))==1)
            r=dot(w,z)
            v=add(w,z,-r)
            # At stationarity the tangential derivative vanishes in
            # addition to the always-zero radial component.
            require(dot(x,action(v,x))==0)
            require(dot(y,action(v,x))==dot(v,g(x,y)))
            require((dot(y,action(v,x))==0)==(abs(r)==1))
            # Check the uniform descent argument. Here norm(v)
            # is a rational square for the double-angle example.
            if abs(r)<1:
                delta=abs(dot(v,orth(z)))
                require(delta**2==1-r*r==norm(v))
                d0=scale(action(v,x),-1/delta)
                require(dot(x,d0)==0 and norm(d0)==1)
                t=delta/20
                y1=add(x,d0,t)
                d=add(g(y1,y1),z,-1)
                require(d==add(scale(g(x,d0),2*t),g(d0,d0),t*t))
                D=norm(y1)
                require(0<D<3 and D*D==norm(g(y1,y1)) and norm(d)<=25*t*t)
                E=D-1-dot(z,d)
                require(0<=E<=norm(d)/2)
                descent=dot(w,g(y1,y1))-D*r
                require(descent==dot(v,d)-r*E)
                require(descent<=-2*t*delta+15*t*t<-t*delta)
                descents+=1
            plus=add(x,w)
            minus=add(x,w,-1)
            p=add(g(x,x),g(w,w))
            require(g(plus,plus)==add(p,g(x,w),2))
            require(g(minus,minus)==add(p,g(x,w),-2))
            require(norm(p)/4+norm(g(x,w))==1+dot(x,w)**2)
            n+=1
    print('Exact double-angle examples and polarization tests',n)
    print('Exact descent tests',descents)
    k=0
    for i,j in product(range(21),repeat=2):
        a,b=1+Q(i,20),1+Q(j,20)
        require(a*b-(a-b)**2/4>=1)
        k+=1
    print('Antipodal norm inequality',k)
    # First-order diagonal derivative of a single state in (2) is
    # independent of angular spin. Check against derivative tables.
    from basis import kernels,basis
    W=kernels(3)[1]
    c=0
    for E,j,p in product([Q(0),Q(14127,10000),Q(2),Q(3),Q(17)],
                         [0,1,2,7],[Q(51813,100000),Q(51818,100000)]):
        d=sum(W[4*k+i,0]*p**i*E**a*(j*(j+1))**b
              for k,(a,b) in enumerate(basis(3)) for i in range(4))
        require((2*d).overlaps(A(2).sqrt()*E-2*p))
        c+=1
    print('First-order state identities',c)


if __name__=='__main__':
    ctx.prec=160
    rational_checks()
    constants()
    test()
    print('MULTIPLICITY AUDIT PASSED')
