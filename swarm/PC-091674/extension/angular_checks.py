"""Finite rational checks of the lens derivative and harmonic separation (A16).
These complement, and are not used in, the asymptotic proof.
"""
from math import comb
from fractions import Fraction as Q
from functools import lru_cache
import folds as f

def bcoef(x,r):
    v=Q(1)
    for j in range(r):
        v*=Q(x-j,j+1)
    return v

@lru_cache(None)
def sine(n,i):
    """[s^i] sin(n arccos(s/2)) for n>0."""
    if i<0: return Q(0)
    if i==0:
        return [0,1,0,-1][n%4]
    if i==1:
        return -Q(n,2)*[1,0,-1,0][n%4]
    # (4-s^2)f''-sf'+n^2 f=0
    return Q((i-2)**2-n**2,4*i*(i-1))*sine(n,i-2)

def arc(k,j,r):
    """[s^r] pi A_{k,v^j} by U3."""
    assert r<k and r>=1
    z=Q(0)
    for a in range(r):
        for b in range(min(j,r-1-a)+1):
            freq=k-a+b
            d=r-1-a-b
            z+=((-1)**(a+b)*comb(k+j,a)*comb(j,b)*
                 (Q(sine(freq-1,d),freq-1)-Q(sine(freq+1,d),freq+1)))
    return -z/k

@lru_cache(None)
def cap(b,q,r):
    """[s^r] int_{s/2}^1 x^b (1-x^2)^(q+1/2) dx, b+r odd."""
    assert (b+r)%2==1
    if r==0:
        # b odd. Substitute 1-x^2.
        return sum(Q((-1)**i*comb(b//2,i),2*q+2*i+3) for i in range(b//2+1))
    if r<=b:
        return Q(0)
    i=(r-b-1)//2
    return -(-1)**i*bcoef(Q(2*q+1,2),i)/(2**r*r)

def direct(k,j,r):
    """Independent evaluation by transverse binomial integration over two caps."""
    assert (k+r)%2
    ans=Q(0)
    for h in range(k//2+1):
        for t in range(j+1):
            v=comb(k,2*h)*(-1)**h*comb(j,t)
            q=h+t
            b=k+2*j-2*q
            # x=-u and x=u-s in the two halves.
            y=(-1)**b*cap(b,q,r)
            y+=sum((-1)**a*comb(b,a)*cap(b-a,q,r-a) for a in range(min(b,r)+1))
            ans+=Q(2*v,2*q+1)*y
    return ans

def check():
    n=0
    for k in range(5,23):
        for r in range(1+k%2,min(11,k),2):
            for j in range(5):
                assert arc(k,j,r)==direct(k,j,r)
                n+=1
    for k in (31,32,53,54,99,100):
        cols=10
        m=[[arc(k,j,1+k%2+2*i) for j in range(cols)] for i in range(cols)]
        assert f.mm(m,f.inverse(m))==[[Q(i==j) for j in range(cols)] for i in range(cols)]
    print("lens overlap derivatives, direct integral vs arc",n,
          "agree. Six rational rank-10 checks passed")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

