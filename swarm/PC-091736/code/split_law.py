"""Evaluate the exact information exponent at any rational power.
Return exponents p and ell for I of order delta^p log(1/delta)^ell.
All operations in the power calculation are rational or integer.
"""
from fractions import Fraction as F
import argparse

def level(q,a,xi,zeta):
    if q==1:
        return min(a,xi)
    if q==2:
        return min(a,(a+1)//2+xi,1+2*xi,zeta)
    return min(a,zeta)

def E(k,q,xi,zeta):
    assert q>=2
    u=min(3,q//2)
    w=min(3,(q+1)//2)
    return max(1+level(u,a,xi,zeta)+level(w,k-1-a,xi,zeta)
               for a in range(k))

def order(j,q,b,alpha):
    """Return (power of delta, power of log(1/delta)), lower power is better."""
    b=F(b);alpha=F(alpha)
    k=j//2
    assert j>=2 and q>=1 and 1<=alpha<2
    zeta=max(F(0),alpha*b/2)
    xi=zeta/(1+alpha)
    if q==1:
        return (2*j-2*min(k,xi)-(1+j%2)*min(0,b),0)
    e=E(k,q,xi,zeta)
    if b>0 and e<=zeta:
        return 2*j-2*e,0
    return 2*j-b-(j%2)*min(0,b)-2*e*(1-1/alpha),int(alpha==1)

def least(j,b,alpha):
    full=order(j,6,b,alpha)
    return next(i for i in range(1,7) if order(j,i,b,alpha)==full)

def calc(j,b,alpha):
    print("j",j,"b",b,"alpha",alpha)
    for q in range(1,7):
        p,h=order(j,q,b,alpha)
        print("q",q,"power",p,"log",h)
    print("least group for full order",least(j,b,alpha))

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--alpha',type=F,default=F(5,3))
    arg.add_argument('--b',type=F,default=F(12,5))
    arg.add_argument('--j',type=int,default=10)
    a=arg.parse_args()
    calc(a.j,a.b,a.alpha)
