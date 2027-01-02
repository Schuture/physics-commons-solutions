"""Exact finite checks for the off-diagonal frame and flat device construction."""
import sympy as s
from fractions import Fraction as Q
from math import comb,factorial
from itertools import product
from collections import defaultdict
from functools import reduce
from operator import mul

def coeffs():
    x,h,z,a,c,nu=s.symbols("x h z a c nu")
    p=(1-x)*h/(1-h*x)
    b=a*p/(1+(1-p)*a*c)
    g=c/(1+b*c)
    rate=h/(1-h*x)
    db=b.diff(x)
    assert s.cancel(db+rate*(a-b)/(1+(a-b)*g))==0
    assert s.cancel(g.diff(x)+db*g**2)==0
    drift=db*z+rate*s.log(1+(a-b)*z)
    assert s.cancel(drift.diff(z).subs(z,g))==0
    c_eq=-z+(1-nu)*a/(1+(1-nu)*a*c)
    assert s.cancel(c_eq+b.subs({h:nu,x:0})+z-a/(1+(1-nu)*a*c))==0
    print("resolvent drift identities",4)

def optical():
    i=s.I
    w=s.Matrix([1+i,2-i,3*i,-1,3])
    V=s.eye(5)-2*(w*w.H).applyfunc(s.expand)/sum(s.expand(x*x.conjugate()) for x in w)
    V=V[:,:3]
    P=(V*V.H).applyfunc(s.expand)
    h=P.diagonal()
    assert all(x>0 for x in h)
    Qm=V.multiply_elementwise(V.conjugate()).applyfunc(s.expand)
    cross=Qm*Qm.T
    coeff={(0,)*5:s.S(1)}
    for a in range(3):
        d=defaultdict(lambda:s.S(0))
        for t,v in coeff.items():
            for l in range(5):
                b=t[:l]+(t[l]+1,)+t[l+1:]
                d[b]+=v*V[l,a]
        coeff={k:s.expand(x) for k,x in d.items()}
    law={t:s.expand(v*v.conjugate())*reduce(mul,(factorial(x) for x in t)) for t,v in coeff.items()}
    assert sum(law.values())==1
    ct=0
    for j in range(5):
        for k in range(5):
            if j==k:continue
            a=sum(p*(t[j]-h[j])*(t[k]-h[k]) for t,p in law.items())
            assert a==s.expand(P[j,k]*P[k,j])-2*cross[j,k]
            ct+=1
    zct=0
    for j in range(5):
        for l in product([-1,0,1],repeat=5):
            if l[j]:continue
            y=sum(p*(h[j]+t[j])*sum(l[k]*(t[k]-h[k]) for k in range(5))**2
                  for t,p in law.items())
            assert y<=20*h[j]*sum(h[k]*l[k]**2 for k in range(5))
            zct+=1
    print("complex covariance and missing-input bounds",ct,zct)

def construction():
    z=s.Symbol('z')
    ntest=0
    for d in range(2,24):
        gen=s.Poly(s.laguerre(d,-z/d),z)
        assert s.expand(sum(s.factorial(j)*gen.nth(j)*(z-1)**j for j in range(d+1))-
                        (1+(z-1)/d)**d)==0
        assert 1-2*gen.nth(2)==Q(1,2)+Q(1,2*d)
        # Each named group, including all allocations of internal coincidences.
        b=d*d
        # Coefficients of (sum z^k/(k!)^2)^b.
        g=[Q(1)]+[Q(0)]*d
        for _ in range(b):
            g=[sum(g[t-j]/factorial(j)**2 for j in range(t+1)) for t in range(d+1)]
        moment=sum(Q(comb(d,j)*(d-1)**(d-j),d**d)**2*
                   Q(factorial(j)**2,b**(2*j))*g[j]*
                   Q((b+1)**(b+j),b**b) for j in range(d+1))
        assert 1<=moment<=1+Q(4,b)
        ntest+=1
    print("parallel groups, binomial generating functions and likelihood norms",ntest)
    ntest=0
    for m in range(2,20):
        for n in range(1,20):
            for k in range(n+1):
                D=lambda j:comb(m+j-1,j)
                invfactor=Q((factorial(n)//factorial(k))**2,
                             factorial(n-k)*(factorial(m+n+k-1)//factorial(m+2*k-1)))
                lhs=invfactor*D(n)/D(k)
                rhs=comb(n,k)*reduce(mul,(Q(m+j,m+j+k) for j in range(k,n)),Q(1))
                assert lhs==rhs
                ntest+=1
    print("Haar projection factorial simplifications",ntest)
if __name__=="__main__":
    coeffs()
    optical()
    construction()
