"""Exact small-instance checks for the change in stability at one half."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, prod, comb
from sympy import Matrix, I, Rational, expand, simplify

def multiplications(columns, squarefree):
    m=len(columns[0])
    cur={(0,)*m:1}
    for c in columns:
        nex=defaultdict(int)
        for x,p in cur.items():
            for i,t in enumerate(c):
                if not t or (squarefree and x[i]):
                    continue
                z=list(x)
                z[i]+=1
                nex[tuple(z)]+=p*t
        cur=nex
    return cur

def test_law(n,lam):
    q=lam*(2-lam)
    u=[[int(a==i)-lam/n for i in range(n)]+[1] for a in range(n)]
    amps=multiplications(u,False)
    law={x:y*y*prod(factorial(z) for z in x)*(q/n)**x[-1] for x,y in amps.items()}
    assert sum(law.values())==1
    # Direct Fock moments against a second calculation on subsets.
    checks=0
    for i,j,l in [(2,0,0),(3,0,0),(4,0,0),(2,2,0),(2,0,1),(0,0,1),(0,0,2)]:
        obs=sum(p*prod(comb(z,a)*factorial(a) for z,a in zip((x[0],x[1],x[-1]),(i,j,l)))
                for x,p in law.items())
        cols=[[row[h] for row in u] for h in [0]*i+[1]*j+[-1]*l]
        ref=sum(x*x for x in multiplications(cols,True).values())*(q/n)**l
        assert obs==ref
        checks+=1
    return checks

def moments():
    # All n! monomial factors are kept in the ordinary occupations.
    total=sum(test_law(n,a) for n in range(2,8) for a in (F(1),F(4,3),F(5,3),F(2)))
    print('Fock against subset moments', total)
    checks=0
    for t in (F(1,5),F(1,2),F(3,4)):
        for x in range(10):
            law=[comb(x,y)*t**y*(1-t)**(x-y) for y in range(x+1)]
            z=comb(x,2)
            err=sum(p*(comb(y,2)-t*t*z)**2 for y,p in enumerate(law))
            assert err==t*t*(1-t*t)*z+6*comb(x,3)*t**3*(1-t)
            checks+=1
    for b in range(2,40):
        t=F(1,b)
        a=1/(1-t)
        q=a*(2-a)
        d=2*a*a
        r=t*(2-t)
        assert (1-r)*(d*t*t/(r-t*t)+q*t/(r-t))==1
        checks+=1
    print('conditional variance and limiting ratio',checks)

def commutator():
    n=4
    g=Matrix([[1+I,2-I,-3+I,1]])
    P=g.adjoint()*g
    A=Matrix(n,n,lambda j,i: 0 if i==j else 1+3*i*j+(i-j)*I)
    assert A==A.adjoint()
    def move(col,b):
        # In unnormalized monomials a double creation in K has factor 1/2.
        out=defaultdict(int)
        for i in b:
            for j in range(n):
                r=list(int(k in b) for k in range(n))
                r[i]-=1
                r[j]+=1
                u=(A[j,i] if r[j]==1 else A[j,i]/2) if col=='K' else P[j,i]
                out[tuple(r)]+=u
        return out
    def pair(x,y):
        return expand(sum(x[k].conjugate()*y[k]*prod(factorial(i) for i in k) for k in x.keys() & y.keys()))
    def c(b,d):
        return expand(pair(move('K',d),move('N',b))-pair(move('N',d),move('K',b)))
    num=0
    AP=A*P-P*A
    for vec in product((0,1),repeat=n):
        b={j for j,z in enumerate(vec) if z}
        assert expand(c(b,b)-sum(AP[i,i] for i in b))==0
        num+=1
    for i,j in permutations(range(n),2):
        others=list(set(range(n))-{i,j})
        for t in [Rational(1,5),Rational(1,2),Rational(5,6)]:
            val=0
            for vec in product((0,1),repeat=len(others)):
                s={l for z,l in zip(vec,others) if z}
                val+=t**len(s)*(1-t)**(len(others)-len(s))*c(s|{i},s|{j})
            assert simplify(val-(1-t)*AP[j,i]-t*A[j,i]*(P[i,i]-P[j,j]))==0
            num+=1
    print("diagonal and averaged commutators",num)

if __name__=='__main__':
    moments()
    commutator()
