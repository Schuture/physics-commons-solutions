"""Integer certificates. Only SymPy, no floating point or network.
Run with assertions enabled. The spin check uses the two rational derivatives
themselves to build the comparison polynomial, including their common factor."""
import sympy as s
assert __debug__
def spin():
    H,E,b,y=s.symbols('H E b y')
    Z=(H**2+(1+2*H)*E**2)/(1-E**2)
    Dh=s.diff(Z,H)/Z
    De=s.diff(Z,E)/Z
    A,h=1+b,b+y
    change={H:h/A,E:b/A}
    den=(A**2-b**2)*A*(A*h**2+(A+2*h)*b**2)
    def pol(q):
        return s.Poly(s.cancel(q),b,y,domain='ZZ')
    N=(1+H)*(H*Dh+E*De)/2
    X=(E*(1+H)*Dh+(H+E**2)*De)/2
    T,V,D=[pol(v.subs(change)*den) for v in (N,X,s.Integer(1))]
    def side(j):
        return pol(h+j*b)**2 * (T*T+j*(T-D)*V)**2 * (T-j*V) * (T*T*(T+D)-j*(T-D)*(T+2*D)*V)
    W=side(1)-side(-1)
    values=W.coeffs()
    print("C5 terms / degree / min / max / sum",len(values), W.total_degree(),min(values),max(values),sum(values))
    assert min(values)>0 and len(values)==637
    assert s.expand(sum(c*b**i*y**j for (i,j),c in W.terms() if i<=3)
            -4*b**3*y**16*(1+y)**4*(2*y**2+4*y+1))==0
    assert s.expand(side(1).as_expr().subs(b,0)-y**18*(1+y)**7*(y+2))==0
    r=s.Symbol('r',positive=True)
    p=r/(1+r)
    a=2/(3+r)
    def I4(u):
        return (r**(-3)-(r+u)**(-3))/6
    k=(1+r)/(r**3*(2+r)**4)
    assert s.factor(I4(p)-k+I4(a)/2-I4(1)-(2*r**2+4*r+1)/(2*r**2*(1+r)**3*(2+r)**4))==0
    print("C5 cubic, constant, quartic rate OK")
def slopes():
    X,Y,q,x,h,w=s.symbols('X Y q x h w')
    W=(1-2*q-x)/(1+x)**3+q**2/(1+x)+(1-q)*(x+q)*(1/(1+x)/(2+x-q)**2+4/(2+x-q)**4)
    expr=W*(1+x)**3*(1+X)**5*(2+x-q)**4
    T=s.Poly(s.cancel(expr.subs(x,q+Y).subs(q,X/(1+X))),Y,X,domain='ZZ')
    print("F1 rows",[[int(T.nth(i,j)) for j in range(6)] for i in range(7)])
    assert T.nth(4,0)>=3 and T.nth(6,2)>=1 and T.nth(5,1)==-1
    assert all(c>=0 or idx==(5,1) for idx,c in T.terms())
    c=h+q
    R=c*(c-w)*(h*w+c)/(q*w*(1+h)*(h*w+2*c))
    D=h*(1+h)*w**2+2*h*c*w+2*c**2
    Rw=-c**2*D/(q*w**2*(1+h)*(h*w+2*c)**2)
    assert s.cancel(s.diff(R,w)-Rw)==0
    z=w/(1+w)
    logz=1-q+h-(1+h)*z+z/D*(h*(1+h)*(h-w)+q*(h**2*(w**2+2*w+3)+h*(w**2+1))+2*q**2*h*(w+2)+2*q**3)
    assert s.cancel(Rw*w*(1+w)*logz+s.diff(R,h)*h*(1+h)+s.diff(R,q)*q*(1-q))==0
    slope=s.cancel(s.diff(logz*w,w)*((1+w)*D)**2)
    T=s.Poly(s.cancel(slope.subs(w,c*Y/(1+Y))*(1+Y)**4/c**4),Y)
    rows=[4*(h+1-q),4*(3*h**2+(7-2*q)*h+4*(1-q)),2*(3*h+4)*(2*h**2+(5-q)*h+3*(1-q)),4*(h+1)*(h+2)**2*(h+1-q),2*(h+1)**3*(h+2)*(1-q)]
    assert T.degree()==4 and all(s.expand(T.nth(i)-v)==0 for i,v in enumerate(rows))
    print("F1 implicit differentiation, five positive coefficients OK")
if __name__=='__main__':
    spin()
    slopes()
