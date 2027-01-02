"""Exact checks of the displaced polynomial, Poisson colors, and hybrid norm."""
from itertools import product, permutations
from math import comb, prod, factorial
import sympy as s

def char(x,r,b):
    return sum(s.binomial(r,j)*(-s.conjugate(b))**(r-j)/b**j*comb(x,j)*factorial(j) for j in range(r+1))

def slots():
    beta=(s.Rational(2,3),s.I*s.Rational(3,2))
    y=(2,1)
    x=s.Symbol('x')
    tests=0
    for k in range(1,5):
        totals=[0]*(k+1)
        for colors in product(range(k),repeat=sum(y)):
            Z=[[k*c.count(j)/b-s.conjugate(b) for j in range(k)] for c,b in zip((colors[:2],colors[2:]),beta)]
            for r in range(k+1):
                totals[r]+=sum(prod(Z[int(i>=r)][j] for i,j in enumerate(order)) for order in permutations(range(k)))
        for r in range(k+1):
            ref=char(y[0],r,beta[0])*char(y[1],k-r,beta[1])
            assert s.expand(totals[r]/(k**sum(y)*factorial(k))-ref)==0
            tests+=1
    print("Charlier slot means:",tests)
    # Covariance of the squarefree color extraction, by centered Poisson
    # monomials as symbolic variables. E X = 0 and E |X|^2 = k.
    tests=0
    for k in range(1,6):
        t=s.symbols('a:'+str(2*k))
        def row(r,s_):
            z={}
            for cols in permutations(range(k)):
                key=tuple(sorted([j for j in cols[:r]]+[k+j for j in cols[r:r+s_]]))
                z[key]=z.get(key,0)+1
            return z
        occ=[(a,b) for a in range(k+1) for b in range(k+1-a)]
        tables=[row(*p) for p in occ]
        for i,(r,s_) in enumerate(occ):
            for j,b in enumerate(occ):
                d=r+s_
                raw=sum(val*tables[j].get(key,0)*k**len(key) for key,val in tables[i].items())
                if i!=j:assert raw==0
                else:assert raw==factorial(k)*factorial(r)*factorial(s_)*factorial(k-d)*k**d
                tests+=1
    print("color inner products and squared norms:",tests)

def polynomials():
    # Drop the common vacuum exponential scalar. Use a complex optical
    # rotation and nontrivial displacements.
    t=s.Symbol('t')
    a,b=s.Rational(3,5),s.Rational(4,5)
    alpha=a*b
    beta1=alpha*(a+s.I*b)
    beta2=alpha*(s.I*b+a)
    x,y=s.symbols('x y')
    u=a*x+s.I*b*y
    v=s.I*b*x+a*y
    l=-alpha*(u+v)
    F=(a+b*(u+alpha))*(a+b*(v+alpha))*sum(l**k/s.factorial(k) for k in range(5))
    H=s.Poly(F,x,y)
    data={(i,j):c for (i,j),c in H.terms() if i+j<=4}
    P=sum(c*x**i*y**j for (i,j),c in data.items())
    pulled=s.Poly(P.subs(x,x-s.conjugate(beta1)).expand(),x,y)
    # For a prefix count d, calculate the remaining polynomial by ordinary
    # multiplication by exp(beta1*x), then compare to Eq. (prefixamp).
    for d in range(6):
        g=s.Poly(sum(pulled.coeff_monomial(x**i*y**j)*y**j*beta1**(d-i)/factorial(d-i)
                     for i in range(d+1) for j in range(5)),y)
        f=s.Poly(sum(c*char(d,i,beta1)*y**j for (i,j),c in data.items()),y)
        for j in range(5):
            assert s.simplify(g.nth(j)*factorial(d)/beta1**d-f.nth(j))==0
    print("displaced complex prefix coefficients: 30")
    # Local exponential moment and linear coefficient identities.
    u=s.Symbol('u',real=True,positive=True)
    B=s.sqrt(u); A=s.sqrt(1-u); al=A*B
    assert s.simplify(B-al*(A+B*al)-u**2*B)==0
    assert s.simplify((B-al*A)**2+(al*B)**2-u**2)==0
    print("residual photon number and linear amplitude passed")
if __name__=='__main__':
    slots()
    polynomials()
