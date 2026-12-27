"""Small checks of the directional mass and plane derivative arguments."""
from math import prod,log,ceil
from fractions import Fraction as Q
from itertools import product
def cond():
    # Spins at x,y outside a two-spin separator S. Cross product observable.
    x,y=0,1
    edges=[(0,1),(0,2),(1,3),(2,3),(2,4),(3,5),(4,5),(5,6),(6,4)]
    S=(2,3)
    states=list(product((1,-1),repeat=7))
    for w in (Q(5,4),Q(8,5)):
        wt={s:w**sum(s[i]*s[j] for i,j in edges) for s in states}
        def stats(vec):
            z=sum(wt[s] for s in vec)
            m=lambda t:sum(wt[s]*prod(s[i] for i in t) for s in vec)/z
            return m,z
        m,Z=stats(states)
        table={k:stats([s for s in states if s[2:4]==k]) for k in product((-1,1),repeat=2)}
        h=table[(1,1)][0]
        r=m((x,y));bound=h((x,))*h((y,))
        assert max(f((x,y))-r for f,z in table.values())<=bound
        assert sum(z*abs(f((x,y))-r) for f,z in table.values())<=2*Z*bound
        # covariance as a two-assignment sum with first and second derivatives
        X=(x,y);A=(4,6);B=(5,6)
        def der(m,L):
            return m(L+B)-m(L)*m(B)
        def sec(m,L):return -2*m(B)*der(m,L)
        diff=0
        for (a,za),(b,zb) in product(table.values(),repeat=2):
            X0=a(X)-b(X)
            t1=a(B)+b(B)-2*m(B)
            t2=der(a,B)+der(b,B)-2*der(m,B)
            diff+=X0*za*zb*((sec(a,A)-sec(b,A))+2*t1*(der(a,A)-der(b,A))+
                              (t1*t1+t2)*(a(A)-b(A)))/(2*Z*Z)
        direct=sec(m,A+X)-sec(m,A)*m(X)-sec(m,X)*m(A)-2*der(m,A)*der(m,X)
        assert diff==direct
        assert abs(direct)<=2*bound*max(
           abs(sec(a,A)-sec(b,A))+8*abs(der(a,A)-der(b,A))+20*abs(a(A)-b(A))
           for (a,_),(b,_) in product(table.values(),repeat=2))
        # mixed J determinant estimate in its determinant form
        for i,j in product(range(7),repeat=2):
            p=m((x,i))*m((y,j));q=m((x,j))*m((y,i))
            C=m(X+(i,j))-r*m((i,j))
            assert 0<=p+q-C and (p+q-C)**2<=4*p*q
        print('weight',w,'mixed J, conditional absolute deviations and second derivative',float(diff),'PASS')
def cut():
    # Partition two-dimensional faces by distance to the preceding edges.
    for n in (8,16,64,256,1024,4096):
        count={}
        def rec(i,j,d):
            dist=min(i,j,n-i-d,n-j-d)
            if dist>=4*d or d==1:
                count[d]=count.get(d,0)+1
            else:
                h=d//2
                for k,l in product((0,h),repeat=2):rec(i+k,j+l,h)
        rec(0,0,n)
        assert sum(k*k*v for k,v in count.items())==n*n
        assert all(v<=80*n/k for k,v in count.items())
        p=1.016
        assert sum(v*(d/n)**p for d,v in count.items())<=80/(1-2**(1-p))
        print('patch side',n,'cells',sum(count.values()),'max normalized count',max(k*v/n for k,v in count.items()))
def composition():
    # Integer refinement of the half path. Maintain rational LP solutions by elimination.
    import random
    import sympy as sp
    rng=random.Random(4491)
    for depth in (3,7,10,16):
        x=tuple(rng.randint(-10**5,10**5) for _ in range(3))
        pending=[(sp.Rational(1,2),tuple(a*2 for a in x))]
        fixed=[]
        def cost(v):return sum(abs(z) for z in v)+7
        for step in range(depth):
            nextp=[]
            for a,v in pending:
                y=tuple(int(z*rng.uniform(.31,.69)) for z in v)
                nextp.extend([(a,y),(a,tuple(i-j for i,j in zip(v,y)))])
            f0=sum(a*cost(v) for a,v in nextp)
            pending=nextp
            prev=len(fixed)
            while len(pending)>3:
                N=sp.Matrix([v for a,v in pending]).T.nullspace()[0]
                if sum(b*cost(v) for b,(a,v) in zip(N,pending))>0:N=-N
                t=min(((1-a)/b if b>0 else -a/b) for b,(a,v) in zip(N,pending) if b)
                pending=[(a+t*b,v) for b,(a,v) in zip(N,pending)]
                fixed.extend(v for a,v in pending if a==1)
                pending=[(a,v) for a,v in pending if a not in (0,1)]
            assert all(0<a<1 for a,v in pending)
            assert sum(cost(v) for v in fixed[prev:])+sum(a*cost(v) for a,v in pending)<=f0
            for k in range(3):
                assert sum(v[k] for v in fixed)+sum(v[k]*a for a,v in pending)==x[k]
        print('linear elimination depth',depth,'fixed',len(fixed),'pending',len(pending),'PASS')
if __name__=='__main__':cond();cut();composition()
