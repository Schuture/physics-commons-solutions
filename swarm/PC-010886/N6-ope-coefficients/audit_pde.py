"""Independent checks via the Casimir equation in two radial variables.

The numerical sample path here computes no level denominator polynomial and
does not project onto Legendre polynomials except for the leading spin.
Use fractions for comparison on small cases, decimal for the large audit.
This module is outside the certificate verifier.
"""
from decimal import Decimal as D
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from sample import dec,legged,r,indices
from radial import require

def series(delta,ell,K,d):
    """G in alternating order, with 4^delta*(a*b)^((delta-ell)/2) stripped.
    Use only for nonsingular triangular pivots, skipping odd levels when d=0.
    Either exact fractions or decimals. See test_pde.py for the operator.
    """
    one=type(delta)(1)
    zero=type(delta)(0)
    c=(delta*(delta-3)+ell*(ell+1))/2
    s=(delta-ell)/2
    m0=ell+K
    residual=[[zero]*(m0+2) for _ in range(m0+2)]
    series={}
    def basic(i,j,w):
        # (a-b)(1-ab) w a^i b^j
        residual[i+1][j]+=w
        residual[i][j+1]-=w
        if i+j+2<=m0:
            residual[i+2][j+1]-=w
            residual[i+1][j+2]+=w
    for m in range(ell,m0+1):
        if (m-ell)%2 and not d:continue
        for j in range(m//2+1):
            i=m-j
            p=i+s
            q=j+s
            g=p*(p-1)+q*(q-1)-c
            if m==ell:
                v=one*comb(2*i,i)*comb(2*j,j)/(-4)**ell
            else:
                t=g-q
                require(t!=0,('resonant test case',delta,ell,m,j))
                # The contribution from (i+1,j-1) is already present.
                v=-residual[i+1][j]/t
            series[i,j]=series[j,i]=v
            # Leading-degree contribution of (i,j) to the next pivot.
            if i>j:residual[i][j+1]+=(p-g)*v
        # Accumulate terms of strictly higher total degree from this level.
        for i in range(m+1):
            j=m-i
            v=series[i,j]
            p=i+s
            q=j+s
            g=p*(p-1)+q*(q-1)-c
            if m+2<=m0:
                residual[i+2][j+1]-=(p+g)*v
                residual[i+1][j+2]+=(q+g)*v
            for k in range(1,m0-m+1):
                u=2 if k%2==0 else 0
                t=d*d*k*(-1)**k
                if not u and not t:continue
                basic(i+k,j,-(u*p+t)*v)
                basic(i,j+k,-(u*q+t)*v)
    return series

@lru_cache(maxsize=100)
def table(delta,ell,K,d):
    T=series(delta,ell,K,d)
    # Coefficients in the reflection-positive ordering must be nonnegative.
    require(min(v*(-1)**(i+j) for (i,j),v in T.items())>=-D('1e-50'),'Fourier sign')
    return T

@lru_cache(maxsize=500)
def projected(L,h,delta,ell,K,d,rev):
    S=table(delta,ell,K,d)
    n=ell+K+1
    exponent=(delta-ell)/2
    A=[legged(L,h,exponent+i) for i in range(n)]
    B=[[D(0)]*n for _ in range(n)]
    for (i,j),v in S.items():
        sign=1 if rev else (-1)**(i+j)
        B[i][j]=v*sign*r**(i+j-ell)
    def dot(p,q):return sum(u*v for u,v in zip(p,q))
    P=list(zip(*A))
    W=[[dot(v,t) for t in B] for v in P]
    return [dot(W[m],P[k]) for m,k in indices(L)]

def block(L,cols,x,y,D0,j,K,odd=False):
    """Compute the four evaluations used by sample, even-only or odd-only."""
    a,b,c,z=cols
    h=(x+y)/2
    d=y-x if odd else D(0)
    def jet(u,rev=False):
        return projected(L,u,dec(D0),j,K,d,rev)
    def dot(p,q):return sum(u*v for u,v in zip(p,q))
    if odd:
        p=[(-1)**(i+k+1)*v for v,(i,k) in zip(c,indices(L))]
        val=dot(p,jet(h))+dot(z,jet(h,True))
        return (D(0),)*3+(val,)
    return dot(a,jet(x)),dot(c,jet(h)),dot(b,jet(y)),D(0)

def check():
    from test_pde import reduced
    from random import Random
    from sample import block as reference
    rng=Random(123008)
    n=m=0
    for ell in range(7):
        for delta,d in [(ell+F(801,100),F(7,6)),(ell+F(101,100),F(4,5)),
                        (ell+F(9,8),F(0)),(ell+F(1503,100),F(0))]:
            S=series(delta,ell,10,d)
            T=reduced(delta,ell,d,10,True)
            require(all(S.get(x,0)==T.get(x,0) for x in S.keys()|T.keys()),('PDE jet',delta,ell,d))
            n+=len(S)
    print('PASS direct series',n,'exact Fourier coefficients',flush=True)
    x,y=D('.518149'),D('1.412625')
    for L,K in [(7,10),(13,18)]:
        cols=[[D(rng.randint(-100,100)) for _ in indices(L)] for i in range(4)]
        for delta,ell,odd in [(F(x),0,True),(F(y),0,False),(F(3),2,False),
                              (F(5),4,False),(F(3),0,True),(F('2.01'),1,True),
                              (F('3.5'),2,True),(F('5.3'),3,True)]:
            a=block(L,cols,x,y,delta,ell,K,odd)
            b=reference(L,cols,x,y,delta,ell,K,odd)
            inds=[3] if odd else range(3)
            for i in inds:
                require(abs(a[i]-b[i])<D('1e-49')*max(1,abs(b[i])),('PDE value',L,ell,i,a[i],b[i]))
                m+=1
    print('PASS numerical contractions',m,flush=True)
if __name__=='__main__':check()
