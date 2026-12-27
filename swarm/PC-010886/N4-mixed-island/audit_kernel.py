#!/usr/bin/env python3
"""Independent exact-arithmetic test of all derivative table entries.

Use a differential equation for the generating function, interpolate
Fourier moments, and keep the rational and sqrt(2) parts symbolic.
This is supplementary to the verifier.
"""
from math import comb
from functools import lru_cache
import sys
from flint import fmpq as Q, fmpq_poly as P, ctx
from basis import kernels, derivatives, basis
from radial import require


def univ(L):
    # F=(1-x)^p exp(v g(x)/sqrt(2)).
    # (1-x) F'=(-p+v sqrt(1-x)/(1+x)) F.
    binom=Q(1)
    f=[]
    out=[[P([1])]]
    for r in range(L):
        f.append(binom-(f[-1] if f else 0))
        binom*=(r-Q(1,2))/(r+1)
        line=[]
        for i in range(r+2):
            u=out[r][i]*P([r,-1]) if i<=r else P()
            if i:
                u+=sum((out[s][i-1]*f[r-s] for s in range(i-1,r+1)),P())
            line.append(u/(r+1))
        out.append(line)
    return out


@lru_cache(None)
def moment(k):
    # Degree k in J, reconstructed at j=0,...,k.
    poly=P()
    v=P([1])
    for j in range(k+1):
        J=Q(j*(j+1))
        m=Q(sum(comb(2*i,i)*comb(2*j-2*i,j-i)*(2*i-j)**(2*k) for i in range(j+1)),4**j)
        poly+=v*((m-poly(J))/v(J))
        v*=P([-J,1])
    return poly


@lru_cache(None)
def expansion(i,j):
    # Coefficients E^a J^b, with sqrt(2) factored out when a is odd.
    values={}
    n=i+j
    scale=Q(1,2**((n+1)//2))
    for k in range(n//2+1):
        u=sum((-1)**d*comb(j,d)*comb(i,2*k-d) for d in range(max(0,2*k-i),min(j,2*k)+1))
        if u:
            for b,x in enumerate(moment(k).coeffs()):
                if x:values[n-2*k,b]=x*u*scale
    return values


def contains(ball,r,surd):
    if not ball.is_finite():return False
    if not r and ball.is_zero():return True
    m=ball.mid().fmpq()
    rad=ball.rad().fmpq()
    if not surd or not r:return abs(m-r)<=rad
    # Compare to r sqrt(2) without the use of approximate square roots.
    if r<0:m=-m
    u,v=m-rad,m+rad
    t=2*r*r
    return v>=0 and v*v>=t and (u<=0 or u*u<=t)


def test(L):
    ctx.prec=160
    u=univ(L)
    A=kernels(L)
    M=basis(L)
    require(len(set(M))==len(M) and set(M)=={(a,b) for a in range(L+1)
            for b in range(L+1) if a+2*b<=L},'monomial indexing')
    count=nonzero=0
    for parity in (0,1):
        pairs=[(r-t,t) for r in range(L+1) if r%2==parity for t in range(r+1) if t<=r-t]
        require(pairs==derivatives(L,parity),'derivative indexing')
        T=A[parity].transpose()
        require(T.nrows()==len(pairs) and T.ncols()==len(M)*(L+1))
        for ix,(r,s) in enumerate(pairs):
            ans={m:P() for m in M}
            for i,w in enumerate(u[r]):
                for j,y in enumerate(u[s]):
                    v=w*y
                    for key,x in expansion(i,j).items():
                        ans[key]+=v*x
            col=0
            for key in M:
                f=ans[key]
                require(f.degree()<=L)
                for n in range(L+1):
                    value=f[n]
                    x=T[ix,col]
                    require(contains(x,value,key[0]%2),'kernel mismatch',r,s,key,n,value,x)
                    count+=1
                    nonzero+=int(bool(value))
                    col+=1
        print('L',L,'parity',parity,'derivatives',len(pairs),'products checked',count,flush=True)
    print('EXACT KERNEL AUDIT PASSED',L,'entries',count,'nonzero',nonzero,flush=True)


if __name__=='__main__':test(int(sys.argv[1]) if len(sys.argv)>1 else 11)
