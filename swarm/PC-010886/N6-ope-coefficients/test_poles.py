"""Test the exact scalar and spinning shortening limits, including residues.
These tests are diagnostics. The checker separately treats each endpoint.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from math import prod
from radial import require,levels,product
from test_blocks import evaluated
from audit_pde import series

def check_numeric():
    # Independent triangular Casimir solution near a pole. The primary
    # of the residue has the opposite parity at first-level shortening.
    R=Decimal
    count=0
    with localcontext() as ctx:
        ctx.prec=100
        for ell in (0,1,2,4):
            s=1 if ell else 2
            j=ell-1 if ell else 0
            a=R(ell+1) if ell else R('.5')
            h=R('1e-30')
            for d in (R(0),R('.5'),R('.89')):
                b=2*ell*d*d/(2*ell+1) if ell else (a-2*d*d)**2/3
                v=series(a+h,ell,8,d)
                w=series(a+s,j,8-s,d)
                # After stripping (AB)^((D-ell)/2), both resonances
                # shift by one power in each Fourier variable.
                for i,k in v:
                    exact=b*w.get((i-1,k-1),R(0))
                    require(abs(h*v[i,k]-exact)<R('1e-24')*(1+abs(exact)),
                            ('near shortening',ell,d,i,k))
                    count+=1
    print('PASS diagnostic near null dimensions, independent PDE',count,'Fourier values',flush=True)

def at(p,x):
    t=F(0)
    for v in reversed(p):t=t*x+v
    return t

def evaluate(L,K,D,mixed,pole):
    c,f,T=levels(L,K,mixed)
    h=[2*D+a for a in f]
    require(h.count(0)==int(pole),'pole multiplicity')
    den=c*prod(t for t in h if t)*(2 if pole else 1)
    r={}
    for n,rows in T.items():
        for j,terms in rows.items():
            r[n,j]=[at(p,D)/den for p in terms]
    return r,den,T

def residual(L,K):
    a=F(L+1) if L else F(1,2)
    j=L-1 if L else 0
    n=1 if L else 2
    # These are polynomials in z = (difference of external dimensions)^2.
    factor=[F(0),F(2*L,2*L+1)] if L else [F(1,12),F(-2,3),F(4,3)]
    v,den,T=evaluate(L,K,a,True,True)
    w,_,_=evaluate(j,K-n,a+n,True,False)
    expected={(r+n,i):product(p,factor) for (r,i),p in w.items()}
    count=0
    for key in v.keys()|expected.keys():
        x,y=v.get(key,[]),expected.get(key,[])
        m=max(len(x),len(y))
        require(x+[0]*(m-len(x))==y+[0]*(m-len(y)),('residue',L,K,key))
        count+=m
    nzero=0
    if L:
        # At external difference zero, cancel the pole by a derivative.
        full=evaluated(a,L,K,F(0),False)
        for n,i in v.keys()|full.keys():
            p=T.get(n,{}).get(i,[[0]])[0]
            dx=at([j*t for j,t in enumerate(p)][1:],a)/den
            require(dx==full.get((n,i),0),('conserved',L,K,n,i))
            nzero+=1
    print('PASS spin',L,'K',K,'residue coefficients',count,
          'conserved-limit coefficients',nzero,flush=True)
    return count,nzero

if __name__=='__main__':
    check_numeric()
    vals=[residual(L,K) for L,K in ((0,8),(1,7),(2,10),(4,13),(0,21),(1,22),(2,21),(7,22),(13,25))]
    print('PASS totals',*(sum(v) for v in zip(*vals)))
