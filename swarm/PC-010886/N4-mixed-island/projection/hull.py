"""Exact four-dimensional intersections and certified two-dimensional projections.

The affine rows (c,g1,...,g4) represent c + g dot X <= 0. The
coordinates are in [-1,1]^4 before imposing these additional half-spaces.
"""
from itertools import combinations
from math import gcd,lcm,isqrt
from flint import fmpq as Q, fmpz_mat as Mat

def need(t,*detail):
    if not t: raise ValueError(detail)


def value(row,p):
    return row[0]+sum(x*y for x,y in zip(row[1:],p))


def points(planes):
    constraints=[[-1]+[s*(i==j) for j in range(4)] for i in range(4) for s in (-1,1)]+planes
    need(all(len(f)==5 and all(type(t) is int for t in f) for f in constraints))
    M=Mat([f[1:] for f in constraints])
    X=set()
    for active in combinations(constraints,4):
        A=Mat([f[1:] for f in active])
        if A.det()==0: continue
        b=Mat([[-f[0]] for f in active])
        x=A.solve(b)
        need(A*x==b,'exact solve')
        if all(y+f[0]<=0 for f,y in zip(constraints,(M*x).entries())):
            X.add(tuple(x.entries()))
    need(X,'empty vertex list')
    return sorted(X)


def physical(box,x):
    return tuple((u+l+(u-l)*v)/2 for (l,u),v in zip(box,x))


def normalized(box,point):
    return tuple((2*v-l-u)/(u-l) for (l,u),v in zip(box,point))


def plane(box,c,g):
    """An affine form in physical units to primitive integers on the cube."""
    c+=sum((v*(l+h)/2 for (l,h),v in zip(box,g)),Q(0))
    values=[c]+[v*(h-l)/2 for (l,h),v in zip(box,g)]
    d=lcm(*(int(z.q) for z in values))
    z=[int(v*d) for v in values]
    t=gcd(*z)
    need(t>0)
    return [v//t for v in z]


def magnitudes(box,bc):
    """Two valid supporting halfspaces from p <= b <= q."""
    l,h=box[2]
    p,q=bc
    m=(l+h)/2
    need(0<l<h and 0<p<q,'magnitude bounds')
    # p^2 u <= r^2 <= (l+h)r-lh and 2m r-m^2 <= r^2 <= q^2 u
    return [plane(box,l*h,[0,0,-l-h,p*p]), plane(box,-m*m,[0,0,2*m,-q*q])]


def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def polygon(P):
    """Return a counterclockwise list. Check every edge on every point."""
    v=sorted({(x,y) for x,y,*_ in P})
    need(len(v)>=3)
    def half(points):
        a=[]
        for p in points:
            while len(a)>1 and cross(a[-2],a[-1],p)<=0:a.pop()
            a.append(p)
        return a[:-1]
    w=half(v)+half(reversed(v))
    need(len(set(w))==len(w)>=3)
    for a,b in zip(w,w[1:]+w[:1]):
        need(all(cross(a,b,p)>=0 for p in v),'support')
    return w


def area(w):
    s=sum(a*d-b*c for (a,b),(c,d) in zip(w,w[1:]+w[:1]))
    need(s>0,'orientation')
    return s/2


def band(points,g):
    y=[sum(t*v for t,v in zip(g,x)) for x in points]
    return min(y),max(y)


def floor(x,n):
    return int((x*10**n).floor())


def show(a,n):
    s=str(abs(a)).zfill(n+1)
    return ('-' if a<0 else '')+s[:-n]+'.'+s[-n:]


def enclosure(X,g,n=11):
    l,h=band(X,g)
    a,b=floor(l,n),-floor(-h,n)
    need(Q(a,10**n)<=l<=h<=Q(b,10**n))
    return show(a,n),show(b,n)



def reciprocal(u,U,n=11):
    # Bounds for a, obtained from the optimized coordinate u=1/a^2.
    need(0<u<=U)
    D=10**n
    p=isqrt(int((D*D/U).floor()))
    q=isqrt(int((D*D/u).floor()))
    if q*q*u<D*D:q+=1
    need(0<p<=q and p*p*U<=D*D<=q*q*u)
    return show(p,n),show(q,n)


def summary(box,planes,bc):
    A=planes+magnitudes(box,bc)
    P=points(A)
    V=[physical(box,x) for x in P]
    W=polygon(V)
    from eliminate import compare
    _,edges,_=compare(A,box,W)
    print("Rational elimination and conic witnesses",len(edges),"edges OK")
    area0=(box[0][1]-box[0][0])*(box[1][1]-box[1][0])
    rel=area(W)/area0
    print('planes',len(planes),'vertices',len(V),'projected',len(W))
    print('relative area <=',show(-floor(-rel,8),8))
    for name,d in [('s',[1,0,0,0]),('e',[0,1,0,0]),('r',[0,0,1,0]),('u',[0,0,0,1]),
                   ('e - 9 s',[-9,1,0,0]),('s - 0.156 e + 0.028 r',[1,Q(-156,1000),Q(28,1000),0])]:
        print(name,'in',*enclosure(V,d))
    print('a in',*reciprocal(*band(V,[0,0,0,1])))
    return V,W,rel
