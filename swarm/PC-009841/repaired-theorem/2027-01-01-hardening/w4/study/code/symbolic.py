"""Exact algebraic checks including the alternative C5 proof loop.
Run after c5_grid.py c5.csv (the comparison file can also be supplied as an argument).
"""
from pathlib import Path
import csv,sys
import sympy as S
assert __debug__
def zero(e):
    assert S.cancel(e)==0,e
def c5():
    # Calculate T+V, T-V and D in polynomial rings. No grid data used until the end.
    P,Q,d,y=S.symbols("P Q d y")
    s=1+2*d+y
    Z=1/(1-P)/(1-Q)-4/(2-P-Q)+1
    D=(1+d)*(1+2*d)*((1+d)*(d+y)**2+(1+3*d+2*y)*d**2)
    tp=(1+2*d)*(2*d+y)*s*(2*d**3+d*d*y+5*d*d+2*d*y+2*d+y)
    tm=y*s*(2*d**3+d*d*y+d*d+2*d*y+y)
    for x,t in [(P,tp),(Q,tm)]:
        zero(D*(x*Z.diff(x)/Z).subs({P:(2*d+y)/s,Q:y/s})-t)
    # SymPy ZZ arrays, check the halving operations in the integer ring.
    def poly(x): return S.Poly(x,d,y,domain=S.ZZ)
    T=poly((tp+tm)/2)
    V=poly((tp-tm)/2)
    D=poly(D)
    L=(T-D)*V
    H=T*T
    K=H*(T+D)
    W={j:poly(y+(1+j)*d)**2*(H+j*L)**2*(T-j*V)*(K-j*(T+2*D)*L) for j in (-1,1)}
    A=W[1]-W[-1]
    assert min(A.coeffs())>=0 and A.nth(3,16)==4
    zero(sum(c*d**i*y**j for (i,j),c in A.terms() if i<=3)
         -4*d**3*y**16*(1+y)**4*(2*y*y+4*y+1))
    zero(W[1].as_expr().subs(d,0)-y**18*(1+y)**7*(2+y))
    file=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('c5.csv')
    with file.open() as f:
        tab=csv.reader(f)
        next(tab)
        expected={(int(i),int(j)):int(v) for i,j,v in tab}
    assert A.as_dict()==expected
    print("C5 derivative identities and low terms passed.")
    print("Coefficient equality against grid",len(expected),A.total_degree(),
          min(A.coeffs()),max(A.coeffs()),sum(A.coeffs()))

def norm():
    K,J,s=S.symbols("K J s")
    d=lambda s:2*s*(2*K+2*s-3)
    zero(d(s)*(4*(J+1)*(K+J+2*s-2)+d(s-1)+2*K+2*J+4*s-4)
         -16*s*(J+s+S.Rational(1,2))*(s+K-S.Rational(3,2))*(J+s+K-1))
    # Check radial differential combination directly at X=Y=1,Z=0
    X,Y,Z=S.symbols('X Y Z', positive=True)
    f=X**J*sum((-1)**j*S.ff(s,j)/S.factorial(j)*(X*Y)**(s-j)*Z**(2*j) for j in range(3))
    def lap(f,x,y):
        return 4*K*f.diff(x)+4*x*f.diff(x,2)+4*Z*f.diff(x,Z)+y*f.diff(Z,2)
    def mix(f):
        return 2*K*f.diff(Z)+4*Z*f.diff(X,Y)+2*X*f.diff(X,Z)+2*Y*f.diff(Y,Z)+Z*f.diff(Z,2)
    g=lap(lap(f,Y,X),X,Y)-mix(mix(f))
    zero(g.subs({X:1,Y:1,Z:0})-16*s*(J+s+S.Rational(1,2))*(s+K-S.Rational(3,2))*(J+s+K-1))
    print("C3 D adjoint multiplier passed.")

def curvature():
    a,r,b,n,h=S.symbols("a r b n h",positive=True)
    A=r*(1+r/a)
    B=r*(1+r)
    C=r*(1+r/b)
    p=r/(1+r)
    ac=2/(3+r)
    theta=1/C+1/(2*A)-1/B
    F2=-a/(2*r*(a+r))+(1-b)/((b+r)*(1+r))
    zero(F2+theta)
    zero(theta.subs(b,p)-(a*(3+r)-2)/(2*(1+r)*(a+r)*(2+r)))
    I4=lambda c:(r**-3-(r+c)**-3)/6
    kap=(r**2/(b*C**4)).subs(b,p)
    mu=(2*r**2+4*r+1)/(2*r**2*(1+r)**3*(2+r)**4)
    zero(I4(p)+I4(ac)/2-I4(1)-kap-mu)
    zero((2/(1+r)-ac)-4/((1+r)*(3+r)))
    print("C5, C6, C9 curvature, critical leading sign and quartic difference passed.")
    f=n*(n-1)/(h*(h+1))
    g=n*(n-h)/(h*(h+1))
    transfer=lambda u:h*u**2+(n*(n-1)-2*h*u)**2/(2*h*(h-1))
    zero(transfer(g)-transfer(f)-n**2*(h-1)/(h*(h+1)))
    c=lambda i:S.ff(n,i)/S.rf(h,i)
    var=h*(c(2)+6*c(3)+(h+5)*c(4))-h**2*c(2)**2
    zero((g-f)*h/var+(h+1)*(h+2)*(h+3)/((h+n)*(n-1)*(h+n+1)))
    print("C8 transfer difference and degree-two coefficient passed.")

if __name__=='__main__':
    norm()
    curvature()
    c5()
