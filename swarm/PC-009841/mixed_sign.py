"""Exact sign computation for mixed.md §2. Tested with SymPy 1.14."""
from sympy import symbols, diff, factor, cancel, Poly, ZZ
p,w,t,x,a,b,f = symbols('p w t x a b f')
d = 1-2*p+w
C = w+(1-t*w*w)*(1/(1-t)-2*p/(1-t*p*p))
v = d*(2*t*diff(C,t)-C*diff(C,w)-C)+2*C*C
F = cancel(factor(v)*(1-t)**2*(1-p*p*t)**2/(2*t))
if not F.is_polynomial(p,w,t):
    raise ValueError('denominators not cleared')
u = x/(1+x)
G = sum(c*x**i*(x*(1+a)+a)**j*b**k*(1+b)**(3-k)*
        (1+a)**(3-j)*(1+x)**(8-i-j) for (i,j,k),c in Poly(F,p,w,t).terms())
D = Poly(G,a,b,x,domain=ZZ)
if min(D.coeffs())<=0 or D.coeff_monomial(1)<=0:
    raise ValueError(D)
def same(x,y):
    if cancel(x-y)!=0:
        raise ArithmeticError(factor(x-y))
alpha = 2*(1+f*x)/(3-f+(1+f)*x)
df = d.subs({p:u,w:x/(x+alpha)})
same(1/df,(1-f)*(2+x)/2+f*(1+x))
same(1/(x*(2+x+f*x))+1/(2*x*(1+x/alpha)),1/(x*(1+x)))
print("Positive integer terms", len(D.terms()))
print("Degrees (a, b, x)",D.degree_list())
print("Constant coefficient",D.coeff_monomial(1))
print("Coefficient sum",sum(D.coeffs()))
print("Value at (2,3,5)",G.subs({a:2,b:3,x:5}))
print("Central identities 2")

