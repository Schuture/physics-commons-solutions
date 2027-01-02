"""Exact regression of the closed-form exponent and its polynomial identities.
These tests are independent of the proofs, including the continuous ranges.
"""
import sympy as S
from fractions import Fraction as F
from itertools import combinations
from math import prod
from split_law import E,least,order

def identities():
    y1,y2,y3,y4=S.symbols('y1:5')
    z1,z2,z3,z4=S.symbols('z1:5')
    assert S.expand(y1*y2-(y1*y2+y1*y3+y2*y3-y3*(y1+y2+y3)+y3**2))==0
    py=y1+y2+y3+y4
    qy=y1+y2;wy=y3+y4
    py2=y1**2+y2**2+y3**2+y4**2
    qz=z1+z2;pz=z1+z2+z3+z4
    r=qz*(py2-py**2+2*py*qy)-2*((z1*y1+z2*y2)*qy-(z1*y1**2+z2*y2**2))
    r+=2*pz*y3*y4-2*((z3*y3+z4*y4)*wy-(z3*y3**2+z4*y4**2))
    assert S.expand(r-2*qz*(y1**2+y2**2))==0
    v=S.symbols('f1:6')
    def elem(X,k):
        return sum(prod(Y) for Y in combinations(X,k))
    e1,e2,e3,e4=(elem(v,i) for i in range(1,5))
    inv=tuple(1/y for y in v[2:])
    u1,u2=elem(inv,1),elem(inv,2)
    a,b=v[:2]
    calc=e2-u2*e4-u1*e3+u1*((a+b)*e2-(a*a+b*b)*e1+a**3+b**3)
    assert S.cancel(calc-a*b)==0
    print('Verified three-slot, four-slot and five-slot polynomial identities.')

def exponent_tests():
    # Units of 1/12 for the two exponents. Test the entire wedge 2*xi <= zeta <= 3*xi.
    # The candidate lower bound is the product split. Obtain the upper comparison
    # independently by enumerating allowed degrees in the generating functions.
    count=0
    def conv(x,y,n):
        return max(x[a]+y[n-a] for a in range(n+1))
    top=60
    N=12
    for x in range(0,12*4+1):
        L=x//N
        def coeff(s,u,n):
            return max(r*x+N*min((s-r)*L+u,n-r*(L+1))
                       for r in range(s+1) if r*(L+1)<=n)
        R=range(top+1)
        U=[coeff(2,1,n) for n in R]
        for z in range(2*x,3*x+1):
            b=[min(n*N,z) for n in R]
            for n in R:
                common=lambda q:coeff(q,q-2,n)
                p=conv(b,b,n)
                high3=min(p,common(3),z+x)
                if n==3*L+1 and z<(2*L+1)*N:
                    high3=min(high3,N*L+z)
                high4=min(p,common(4))
                if n==4*L+5 and x-L*N<z-(2*L+1)*N<2*(x-L*N):
                    high4=min(high4,z+(L+1)*N+x)
                high5=min(p,max(common(4),conv(b,U,n)))
                k=n+1
                q2=min(N*k,N*((k+1)//2)+x,N+2*x)
                q6=min(N*k,N*((k+1)//2)+z,N+2*z)
                def single(i,a):
                    if i==1:return min(N*a,x)
                    if i==2:return min(N*a, N*((a+1)//2)+x, N+2*x,z)
                    return min(N*a,z)
                def lower(q):
                    return N+max(single(q//2,u)+single((q+1)//2,n-u) for u in range(n+1))
                expected=[q2,N+high3,N+high4,N+high5,q6]
                assert expected==[lower(i) for i in range(2,7)],(x,z,n,expected)
                assert expected==sorted(expected)
                if n<10:
                    assert expected==[E(k,q,F(x,N),F(z,N))*N for q in range(2,7)]
                count+=1
    print(count,'integer-lattice points, k=1..61. Every upper and lower exponent agrees.')

def phase():
    # A rational line arrangement exhausts the breakpoints for each tested
    # slope on zeta in [0, g*k], using integer intercepts and the possible slopes.
    for alpha in [F(1),F(5,3)]:
        checks=0
        for k in range(1,10):
            g=1+alpha
            slopes={v/g+w for v in range(5) for w in range(3)}
            points={F(0),g*k}
            for a,b in combinations(slopes,2):
                for i in range(1,k+2):
                    t=i/abs(a-b)
                    if t<=g*k:points.add(t)
            pts=sorted(points)
            points|={(a+b)/2 for a,b in zip(pts,pts[1:])}
            for z in points:
                for j in [2*k,2*k+1]:
                    best=least(j,2*z/alpha,alpha)
                    if z==k:
                        assert best==(2 if g*(k//2)<=k else 3)
                    if alpha==1 or k==1:
                        assert best==(1 if z>=g*k else 2)
                    if alpha==F(5,3) and k==5:
                        want=(2 if z==0 else 4 if z<=F(8,5) else 6 if z<F(8,3)
                              else 4 if z<3 else 3 if z<F(16,3)
                              else 2 if z<F(40,3) else 1)
                        assert best==want,(j,z,best,want)
                    for q in [1,2,3,4,5,6]:
                        recovery=(g*k if q==1 else max(k,g*(k//2)) if q==2 else k)
                        p,ell=order(j,q,2*z/alpha,alpha)
                        if z==k:
                            # At the first calibrated rate check the exact loss, in powers of d.
                            xi=k/g
                            loss=(k-xi if q==1 else max(0,k//2-xi,k-1-2*xi) if q==2 else 0)
                            assert (p,ell)==(2*j-2*k+2*loss,0)
                        assert ((p,ell)==(2*j-2*k,0))==(z>=recovery)
                    checks+=1
        print('alpha',alpha,'tested',checks,'points on borders and interiors, k=1..9.')
if __name__=='__main__':
    identities()
    exponent_tests()
    phase()
