"""Check the one-move expansion with all exclusions and the scalar identity."""
from itertools import product
from math import prod, factorial
import sympy as sp
from sympy import Matrix, I, Rational as R, conjugate as bar, expand

def scalar():
    t,x,y,z=sp.symbols('t x y z',positive=True)
    r=t*(2-t)
    p=9*t**2/(1+8*t**2)
    v=t*(1-t)
    a=(4*t-1)/(2*sp.sqrt(2)*t)
    g=(4*t-1)*x**2-2*sp.sqrt(2)*t*x*y-z**2
    assert sp.simplify(p*(v*x*x+t*t*y*y+t*z*z)-(sp.sqrt(2)*v*x+t*t*y)**2-t*t*z*z -
        3*t*t*(t-1)*(2*t-1)*g/(1+8*t*t) -
        2*t*t*(1-t)*(t+1)*(4*t*t*(y-a*x)**2+z*z)/(1+8*t*t))==0
    poly=8*t**3-24*t**2+9*t+5
    assert sp.cancel(r**2-p-t**2*(t-1)*poly/(1+8*t**2))==0
    assert sp.cancel(r-p-2*t*(1-t)*(2*t-1)**2/(1+8*t**2))==0
    lo=R(86536508,10**8)
    hi=lo+R(1,10**8)
    assert poly.subs(t,lo)>0>poly.subs(t,hi)
    print("three identities, cubic root in",lo,hi)

def moves():
    n=5
    m=n+2
    g=[1+3*I,2*I,3-I,4,1-I,3*I,1]
    def M(j,i):
        return expand(bar(g[j])*g[i])
    def f(y,x):
        a=sum((l+1)**2*b for l,b in enumerate(x))
        b=sum((l+1)**2*b for l,b in enumerate(y))
        return (a+2)*(b+2)+I*(a-b)**3
    def occ(S):
        return tuple(int(k in S) for k in range(m))
    def move(x,j,k):
        return tuple(b+int(p==j)-int(p==k) for p,b in enumerate(x))
    def val(a,b,restriction):
        return sum(M(j,k)*bar(f(move(a,j,k),b))*sp.sqrt(1+int(j!=k)*a[j])
                   for j,k in product(range(m),repeat=2) if a[k] and restriction(j,k))
    tests=0
    for i,j in product(range(n),repeat=2):
        if i==j: continue
        others=sorted(set(range(n))-{i,j})
        for pattern in product((0,1),repeat=len(others)):
            S={v for v,q in zip(others,pattern) if q}
            A=occ(S|{i})
            B=occ(S|{j})
            ok=lambda j,k: i in (j,k)
            # Restrict N to indices touching sensor i in both inner products.
            full=val(A,B,ok)-bar(val(B,A,ok))
            pred=M(i,i)*f(B,A)+M(j,i)*(f(B,B)-f(A,A))
            pred+=sum(M(k,i)*bar(f(move(A,k,i),B))*sp.sqrt(1+A[k])
                      for k in set(range(m))-{i,j})
            pred-=sum(M(k,i)*f(move(B,i,k),A) for k in S)
            pred+=sum(sp.sqrt(2)*M(i,k)*bar(f(move(A,i,k),B)) for k in S)
            assert expand(full-pred)==0
            tests+=1
    print('all terms at one sensor',tests)

if __name__=='__main__':
    scalar()
    moves()
