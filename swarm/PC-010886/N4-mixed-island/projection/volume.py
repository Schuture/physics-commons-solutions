"""Four-dimensional outer volume, by exact vertex and simplex arithmetic.

This extra calculation uses only the standard library. The physical
inputs are passed by corollaries.py after verifying the half-spaces.
"""
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from math import factorial,lcm,prod
from functools import lru_cache


def need(ok,*detail):
    if not ok:raise ValueError(detail)


@lru_cache(None)
def signs(d):
    return [(p,(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:]))
            for p in permutations(range(d))]


def det(A):
    return sum(s*prod(row[i] for row,i in zip(A,p)) for p,s in signs(len(A)))


def dot(row,v):
    need(len(row)==len(v)+1)
    return row[0]+sum(q*x for q,x in zip(row[1:],v))


def vertices(C):
    """Enumerate independent active sets using integer Cramer's rule."""
    d=len(C[0])-1
    need(d>0 and all(len(row)==d+1 for row in C))
    rows=[]
    for row in C:
        f=lcm(*(x.denominator for x in row))
        rows.append([int(f*x) for x in row])
    result=set()
    for active in combinations(rows,d):
        m=[a[1:] for a in active]
        z=det(m)
        if not z:continue
        b=[-a[0] for a in active]
        y=[det([t[:k]+[p]+t[k+1:] for t,p in zip(m,b)]) for k in range(d)]
        if z<0:z,y=-z,[-t for t in y]
        if any(a[0]*z+sum(t*w for t,w in zip(a[1:],y))>0 for a in rows):continue
        v=tuple(Q(t,z) for t in y)
        need(all(dot(a,v)==0 for a in active))
        result.add(v)
    need(result and all(dot(a,v)<=0 for v in result for a in C))
    return sorted(result)


def volume(C,V):
    """Cone each face from a vertex towards all boundary faces missing it.
    Only an upper bound by a sum of simplex volumes is needed.
    """
    d=len(V[0])
    active=[frozenset(i for i,v in enumerate(V) if dot(z,v)==0) for z in C]

    def cones(S,k):
        need(S)
        a=min(S)
        if len(S)==1:
            yield [a]*(k+1)
            return
        need(k>=1)
        others={q&S for q in active if a not in q and q&S}
        need(others,'no opposite face')
        for J in others:
            for lower in cones(J,k-1):yield [a]+lower

    total=Q(0)
    count=0
    for start,*others in cones(frozenset(range(len(V))),d):
        need(len(others)==d)
        t=abs(det([[a-b for a,b in zip(V[i],V[start])] for i in others]))
        total+=t
        count+=int(t>0)
    return total/factorial(d),count


def projection(V):
    """Exact signed area in normalized X_s,X_e coordinates."""
    def cross(a,b,c):
        return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    pts=sorted({v[:2] for v in V})
    def build(seq):
        t=[]
        for v in seq:
            while len(t)>=2 and cross(t[-2],t[-1],v)<=0:t.pop()
            t.append(v)
        return t[:-1]
    P=build(pts)+build(reversed(pts))
    need(len(P)>=3 and len(set(P))==len(P))
    total=0
    for a,b in zip(P,P[1:]+P[:1]):
        need(all(cross(a,b,v)>=0 for v in pts))
        total+=a[0]*b[1]-a[1]*b[0]
    return total/2


def tests():
    for d in range(1,5):
        I=[[s*int(i==j) for i in range(d)] for s in (1,-1) for j in range(d)]
        cube=[[-1]+v for v in I]
        simplex=[[0]+v for v in I[d:]]+[[-1]+[1]*d]
        for C,w in ((cube,2**d),(simplex,Q(1,factorial(d)))):
            V=vertices(C)
            need(volume(C,V)[0]==w and volume(C,list(reversed(V)))[0]==w)
            if d==2:need(projection(V)==w)
    # Nonsimple at each vertex. A duplicated inequality is harmless.
    C=[[-1]+list(v) for v in product([-1,1],repeat=3)]
    C.append(C[0])
    V=vertices(C)
    need(len(V)==6 and volume(C,V)[0]==Q(4,3) and projection(V)==2)
    print('Cube, simplex and octahedron volume tests passed')


def check(D,area,box,af,bf):
    C=list(D.values())
    need(len(C)==19 and list(D)[:8]==['s-','s+','e-','e+','r-','r+','u-','u+'])
    for i,z in enumerate(C[:8]):
        need(z==[-1]+[(-1)**(1+i%2)*int(i//2==k) for k in range(4)])
    V=vertices(C)
    need(all(len(v)==4 and all(abs(z)<=1 for z in v) for v in V))
    actual=projection(V)/4
    need(0<actual<=area)
    x,n=volume(C,V)
    y,m=volume(C,list(reversed(V)))
    need(x==y and x>0)
    fraction=x/16
    # det d(a,b)/d(r,u) in absolute value is 1/(2u^2)=a^4/2.
    # Convert the denominator of the relative volume as well.
    dr,du=[h-l for l,h in box[2:]]
    physical=fraction*af[1]**4/2*dr*du/((af[1]-af[0])*(bf[1]-bf[0]))
    need(fraction<Q('.011074') and physical<Q('.015223'),'4-D volume')
    print('Rational volume proof:',len(V),'feasible vertices,',n,m,'nonzero simplices')
    print('Area fraction at most',-(-actual*10**8//1),'/ 100000000')
    print('Volume fractions at most',-(-fraction*10**8//1),-(-physical*10**8//1),
          '/ 100000000 (initial s,e,r,u and refined s,e,a,b boxes)')
    print('PHYSICAL VOLUME VERIFIED fraction < 0.015223')


if __name__=='__main__':tests()
