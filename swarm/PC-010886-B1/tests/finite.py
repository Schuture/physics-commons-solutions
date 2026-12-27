"""Small finite Ising examples. Python 3 standard library only.
All assertions use integers or fractions. These tests are not proofs of general inequalities.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
from math import prod

def dot(p, q):
    return sum(a*b for a,b in zip(p,q))

def add(a,b,c=1):
    return tuple(x+c*y for x,y in zip(a,b))

def submasks(mask):
    m=mask
    while True:
        yield m
        if not m: return
        m=(m-1)&mask

def inverse_solve(A,b):
    a=[list(map(F,row))+[F(v)] for row,v in zip(A,b)]
    for i,r in enumerate(a):
        assert r[i]>0
        a[i]=[x/r[i] for x in r]
        for j,s in enumerate(a):
            if j!=i: a[j]=[x-s[i]*y for x,y in zip(s,a[i])]
    return [r[-1] for r in a]

def test_graph(n,ee,quanta,mirror=None):
    # Each entry quanta[i] is exp(K_i)>1.
    print("vertices",n,"edges",ee,"exp(couplings)",' '.join(map(str,quanta)))
    V=(1<<n)-1
    inds=range(n)
    bits=tuple(1<<i for i in inds)
    X=[tuple(int(i==j) for i in inds) for j in inds]
    edge_bits=[bits[i]|bits[j] for i,j in ee]
    rows=[]
    for s in product([-1,1],repeat=n):
        sgn=[prod(s[i] for i in inds if mask&bits[i]) for mask in range(V+1)]
        weights=[1+(z*z-1)/(z*z+1)*s[i]*s[j] for (i,j),z in zip(ee,quanta)]
        rows.append((sgn,weights))
    @cache
    def moments(Q=V):
        A=[F(0)]*(V+1)
        for sgn,weights in rows:
            w=prod(y for y,e in zip(weights,edge_bits) if not e&~Q)
            for m in submasks(Q):
                A[m]+=sgn[m]*w
        return A[0]/(1<<n),[x/A[0] for x in A]
    @cache
    def gram(Q=V):
        m=moments(Q)[1]
        return [[m[i^j] if Q&i and Q&j else 0 for j in bits] for i in bits]
    def G(f,h,Q=V):
        return dot(f,[dot(g,h) for g in gram(Q)])
    @cache
    def J(i,j,k,l,Q=V):
        g=gram(Q)
        return (g[i][j]*g[k][l]+g[i][k]*g[j][l]+g[i][l]*g[j][k]-
                moments(Q)[1][bits[i]^bits[j]^bits[k]^bits[l]])/2
    z,m=moments()
    g=gram()
    assert all(x>=0 for x in m)
    assert all(m[x^y]>=m[x]*m[y] for x,y in product(range(V+1),repeat=2))
    # Summed current count weights after division by cosh(K), indexed by
    # zero / even positive / odd. Record all occupied edges by their bit mask.
    ew=[(2*q/(q*q+1),(q-1)**2/(q*q+1),(q*q-1)/(q*q+1)) for q in quanta]
    cw=[Counter() for _ in range(V+1)]
    for c in product(range(3),repeat=len(ee)):
        bd=oc=0
        for i,t in enumerate(c):
            if t: oc|=1<<i
            if t==2: bd^=edge_bits[i]
        cw[bd][oc]+=prod(w[t] for w,t in zip(ew,c))
    assert all(sum(d.values())==z*x for x,d in zip(m,cw))
    @cache
    def comp(oc,i):
        A=bits[i]
        while True:
            prev=A
            for j,e in enumerate(edge_bits):
                if oc&(1<<j) and e&A: A|=e
            if prev==A: return A
    @cache
    def marked(i,j,k=-1,l=-1,single=False):
        d=Counter()
        other=({0:F(1)} if single else cw[0 if k<0 else bits[k]^bits[l]])
        for a,x in cw[bits[i]^bits[j]].items():
            for b,y in other.items(): d[comp(a|b,i)]+=x*y
        return {a:x/(z if single else z*z) for a,x in d.items()}
    @cache
    def hit(i,S):
        return sum(p for A,p in marked(i,i).items() if A&S)
    # Test Huang (2.4)-(2.7), (4.5)-(4.7) and positivity of three losses.
    count=0
    for i,j,k,l in product(inds,repeat=4):
        v=J(i,j,k,l)
        q=marked(i,j)
        assert 0<=v<=g[i][j]*g[k][l]
        assert v==sum(p for A,p in marked(i,j,k,l).items() if A&bits[k])
        assert sum(p for A,p in q.items() if A&bits[k])==g[i][k]*g[j][k]
        assert sum(p*(g[k][l]-gram(V^A)[k][l]) for A,p in q.items())==v
        second=sum(p*(g[k][l]-gram(V^A)[k][l])**2 for A,p in q.items())
        assert sum(p for A,p in q.items() if A&bits[k] and A&bits[l])==(
               g[k][l]*(g[i][k]*g[j][l]+g[i][l]*g[j][k])-second)
        assert sum(p*(g[k][i]-gram(V^A)[k][i])*(g[k][j]-gram(V^A)[k][j])
                   for A,p in marked(l,l).items())==second<=g[k][l]*v,(i,j,k,l,second,g[k][l]*v)
        count+=1
    for mask in submasks(V):
        keep=[i for i in inds if mask&bits[i]]
        for i,j,k,l in product(keep,repeat=4): assert 0<=J(i,j,k,l,mask)<=J(i,j,k,l)
    for i,j,l in product(inds,repeat=3):
        assert sum(p*hit(l,A) for A,p in marked(i,j,single=True).items())<=2*g[i][l]*g[j][l]
    # General signed tests for DSS's fourth derivative sign and erasure.
    for v in [(1,-1,2,-3,1,0)[:n],tuple(range(n)),tuple((-1)**i for i in inds)]:
        for k,l in product(inds,repeat=2):
            assert sum(v[i]*v[j]*J(i,j,k,l) for i,j in product(inds,repeat=2))>=0
    if mirror:
        for i,j,S in mirror:
            assert hit(i,S)<=2*g[i][j]
            # Restrict the vacuum graph arbitrarily on either side.
            for Q in submasks(V):
                if not Q&bits[i]: continue
                # Recompute via the component partition function formula
                # for two vacua. The probability of a given component
                # is internal connected weight times Z(out)^2 / Z(whole)^2.
                qs=0
                def zraw(mask):
                    return moments(mask)[0]*prod((q+1/q)/2 for q,e in zip(quanta,edge_bits) if not e&~mask)
                for A,p in marked(i,i).items():
                    if A&S and not A&~Q:
                        qs+=p*(zraw(V)/zraw(V^A)*zraw(Q^A)/zraw(Q))**2
                assert qs<=2*g[i][j]
    print('  moment/current partition agreement; visits, intersections, erasures:',count,'ordered quartets')
    print('  DSS Hessian, Griffiths, erasure monotonicity, hits and mixed-graph comparison passed')
    for U in [tuple([1]*n),tuple(i%3+1 for i in inds)]:
        h=[dot(U,row) for row in g]
        g0=G(U,U)
        j0=sum(U[i]*U[j]*U[k]*U[l]*J(i,j,k,l) for i,j,k,l in product(inds,repeat=4))
        assert j0<=g0*g0
        for l in inds:
            assert sum(p*(g0-G(U,U,V^A))**2 for A,p in marked(l,l).items())<=(
                  h[l]*sum(U[i]*U[j]*U[k]*J(i,j,k,l) for i,j,k in product(inds,repeat=3)))
        assert 2*j0<=3*sum(U[i]*U[j]*p*(g0-G(U,U,V^A)) for i,j in product(inds,repeat=2)
                             for A,p in marked(i,j,single=True).items())
        # Check one-bubble lower bound and weighted upper via a variable neighborhood.
        assert sum(x**4 for x in h)**2<=8*j0*sum(g[i][j]**2*h[i]**2*h[j]**2 for i,j in product(inds,repeat=2))
        for inc in [0,1,n]:
            N=[[i for i in inds if abs(i-j)<=inc] for j in inds]
            # Divide each predictor coefficient lambda_i by its own bubble mass.
            B=[sum(g[i][j]**2 for j in N[i]) for i in inds]
            bh=[max(h[i] for i in N[j]) for j in inds]
            assert j0*min(B)<=6*sum((a*b)**2 for a,b in zip(h,bh))
        # projection with nonnegative coefficients by enumerating active supports
        P=[0]*(V+1)
        for Q in range(1,V+1):
            I=[i for i in inds if bits[i]&Q]
            x=inverse_solve([[g[i][j] for j in I] for i in I],[h[i] for i in I])
            if min(x)>=0: P[Q]=dot(x,[h[i] for i in I])
        for S in submasks(V):
            ps=max(P[B] for B in submasks(S))
            assert g0-G(U,U,V^S)<=ps
            for inc in [0,1,n]:
                N=[[i for i in inds if abs(i-j)<=inc] for j in inds]
                B=[sum(g[i][j]**2 for j in N[i]) for i in inds]
                bh=[max(h[i] for i in N[j]) for j in inds]
                assert ps*min(B)<=2*sum(bh[i]**2*hit(i,S) for i in inds)
        print('  U =',U,'G(U,U) =',g0,'J/G² =',j0/g0**2)
        print('  prediction vs. deletion and visits, bulk erasure and both bubble tests passed')
    print('  PASS')

def four_colors():
    # Four-colour combinatorics at fixed labelled edge totals
    tests=0
    max_ratio=F(0)
    for es in [[(0,1),(1,2),(2,3),(3,0),(1,3),(0,2)],[(0,4),(1,4),(2,4),(3,4),(1,2),(1,2)],
               [(0,1),(2,3)],[(0,1),(2,3),(1,4),(2,4),(1,2)],[(0,2),(1,2),(2,3),(0,4),(3,4),(0,3)]]:
        bd=0
        for i,j in es: bd^=(1<<i)^(1<<j)
        labs=[i for i in range(5) if bd>>i&1]
        while len(labs)<4: labs.extend([2,2])
        assert len(labs)==4
        D=Counter()
        for c in product(range(4),repeat=len(es)):
            b=[0]*4
            for col,(i,j) in zip(c,es): b[col]^=(1<<i)^(1<<j)
            D[tuple(b)]+=1
        L=D[bd,0,0,0]
        R=[]
        for j in labs[1:]:
            b=(1<<labs[0])^(1<<j)
            R.append(D[b,bd^b,0,0])
        T=(sum(R)-L)//2
        assert L==sum(R)-2*T
        assert 0<=T<=min(R)
        assert L*L<=sum(x*x for x in R)
        for x,y in combinations(R,2):
            assert x*y<=T*(x+y)
            if T*(x+y)>0: max_ratio=max(max_ratio,F(x*y,T*(x+y)))
        tests+=1
    print('four-colour tests',tests,'largest R1 R2 / (T (R1+R2))',max_ratio)

if __name__=='__main__':
    four_colors()
    test_graph(4,[(0,1),(1,2),(2,3),(3,0),(1,3)],list(map(F,['5/4','3/2','7/6','6/5','4/3'])))
    # A 3-by-2 rectangle, mirror through the middle pair.
    test_graph(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)],
               [F(5,4)]*7,[(0,4,12),(1,5,12)])
