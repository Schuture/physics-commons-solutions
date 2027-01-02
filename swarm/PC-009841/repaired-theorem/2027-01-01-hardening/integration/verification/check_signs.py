"""Reconstruct C5 by two methods, and both F1 slope comparisons."""
from fractions import Fraction as F
from math import factorial, comb
assert __debug__

def site(b,y):
    # P=t exp(z/2), Q=t exp(-z/2). Differentiate before substitution.
    den=1+2*b+y
    P,Q=F(2*b+y,den), F(y,den)
    G=1/((1-P)*(1-Q))
    Z=G-4/(2-P-Q)+1
    i,j=(s*(G/(1-s)-4/(2-P-Q)**2)/Z for s in (P,Q))
    N,X=(i+j)/2,(i-j)/2
    D=(1+b)*(1+2*b)*((1+b)*(b+y)**2+(1+3*b+2*y)*b**2)
    T,V=N*D,X*D
    assert T.denominator==V.denominator==1
    T,V=int(T),int(V)
    # Verify the degree-six factorizations of T +/- V at these points.
    assert T+V==(1+2*b)*(2*b+y)*den*(2*b**3+b*b*y+5*b*b+2*b*y+2*b+y)
    assert T-V==y*den*(2*b**3+b*b*y+b*b+2*b*y+y)
    u=X/N; p=(N-1)/N; w=(N-1)*(N+2)/(N*(N+1))
    assert 0<p<w<1 and 0<u<1
    def side(sign):
        # Cleared exp(2 derivative) in normalized variables.
        result=(b+y+sign*b)**2*T**7*(T+D)*(1+sign*p*u)**2*(1-sign*u)*(1-sign*w*u)
        assert result.denominator==1 and result>0
        return int(result)
    return side(1),side(-1)

def interpolate(a):
    """Values at 1,...,d+1 to ascending power coefficients by Newton differences."""
    m=len(a)
    ans=[0]*m
    basis=[1]
    for i in range(m):
        coeff,r=divmod(a[0],factorial(i))
        assert r==0
        for k,h in enumerate(basis):
            ans[k]+=coeff*h
        a=[q-p for p,q in zip(a,a[1:])]
        basis=[p-(i+1)*q for p,q in zip([0]+basis,basis+[0])]
    return ans

def coeff(a):
    # Preserve row direction for B, columns for y.
    return list(zip(*(interpolate(c) for c in zip(*(interpolate(r) for r in a)))))

def interpolation():
    # D deg <=5, T,V deg <=6 imply side deg <=2+24+6+18=50.
    nodes=range(1,52)
    pairs=[[site(b,y) for y in nodes] for b in nodes]
    plus=coeff([[p for p,q in row] for row in pairs])
    diff=coeff([[p-q for p,q in row] for row in pairs])
    assert all(plus[0][j]==2*comb(7,j-18)+comb(7,j-19) if j>=19
               else plus[0][j]==(2 if j==18 else 0) for j in range(51))
    def c4(j): return comb(4,j) if j>=0 else 0
    assert all(diff[3][j]==4*(c4(j-16)+4*c4(j-17)+2*c4(j-18)) for j in range(51))
    terms=[(i,j,v) for i,row in enumerate(diff) for j,v in enumerate(row) if v]
    assert min(i for i,j,v in terms)==3
    co=[v for i,j,v in terms]
    stats=len(terms), max(i+j for i,j,v in terms), min(co), max(co), sum(co)
    assert min(co)>0
    print("nonzero total_degree minimum maximum sum")
    print(*stats)
    print("B^0 of positive side, B^{0,1,2,3} of difference: exact pass")
    assert stats==(637,47,4,63180258621935104,2265159627984863232)
    return {(i,j):v for i,j,v in terms}
import sympy as sy
from pathlib import Path
import re
def test_c5():
    b,y=sy.symbols('d y')
    d,y=sy.Poly(b,b,y),sy.Poly(y,b,y)
    s=1+2*d+y
    D=(1+d)*(1+2*d)*((1+d)*(d+y)**2+(1+3*d+2*y)*d**2)
    plus=(1+2*d)*(2*d+y)*s*(2*d**3+d**2*y+5*d**2+2*d*y+2*d+y)
    minus=y*s*(2*d**3+d**2*y+d**2+2*d*y+y)
    T=(plus+minus).exquo_ground(2)
    V=(plus-minus).exquo_ground(2)
    L=(T-D)*V
    def W(j):
        return (d+y+j*d)**2*(T*T+j*L)**2*(T-j*V)*(T*T*(T+D)-j*(T+2*D)*L)
    poly=(W(1)-W(-1)).as_dict()
    assert poly==interpolation() and poly[3,16]==4
    print('C5 interpolation agrees with integer expansion coefficient by coefficient')

def test_f1():
    X,Y,h,q,w=sy.symbols('X Y h q w')
    x=q+Y
    p=((1-2*q-x)+q**2*(1+x)**2)*(2+x-q)**4+(1-q)*(x+q)*((1+x)**2*(2+x-q)**2+4*(1+x)**3)
    A=sy.Poly(sy.cancel((1+X)**5*p.subs(q,X/(1+X))),Y,X)
    tex=(Path(__file__).resolve().parents[1]/'paper/app_info.tex').read_text()
    table=tex.split('starting at zero of',1)[1].split(r'\begin{pmatrix}',1)[1].split(r'\end{pmatrix}',1)[0]
    printed=list(map(int,re.findall('-?[0-9]+',table)))
    assert A.degree_list()==(6,5) and printed==[A.nth(i,j) for i in range(7) for j in range(6)]
    assert [k for k,v in A.terms() if v<0]==[(5,1)]
    assert A.nth(5,1)==-1 and A.nth(4,0)==3 and A.nth(6,2)==1
    c=h+q
    D=h*(1+h)*w**2+2*h*c*w+2*c**2
    B=c*(c-w)*(h*w+c)/(q*w*(1+h)*(h*w+2*c))
    R=sy.cancel(-(h*(1+h)*B.diff(h)+q*(1-q)*B.diff(q))/(w*(1+w)*B.diff(w)))
    J=1-q+h-(1+h)*w/(1+w)+w/((1+w)*D)*(h*(1+h)*(h-w)+q*(h**2*(w**2+2*w+3)+h*(w**2+1))+2*q**2*h*(w+2)+2*q**3)
    assert sy.cancel(R-J)==0
    B1=sy.cancel((w*R).diff(w)*((1+w)*D)**2)
    G=sy.Poly(sy.cancel(B1.subs(w,c*Y/(1+Y))*(1+Y)**4/c**4),Y)
    coeff=[4*(h+1-q),4*(3*h**2+(7-2*q)*h+4*(1-q)),
           2*(3*h+4)*(2*h**2+(5-q)*h+3*(1-q)),4*(h+1)*(h+2)**2*(h+1-q),
           2*(h+1)**3*(h+2)*(1-q)]
    assert G.degree()==4 and all(sy.expand(G.nth(i)-x)==0 for i,x in enumerate(coeff))
    print('F1 matrix, dominance terms, implicit derivative and all five slope coefficients agree')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    test_c5()
    test_f1()
