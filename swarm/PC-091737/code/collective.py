"""Exact regression checks of the auxiliary optical formulas (section 28)."""
import sympy as sp
from itertools import product
from math import factorial as fac, prod, comb
from collections import defaultdict
from functools import lru_cache
R=sp.Rational
rt=sp.sqrt(2)
I=sp.I
V=sp.Matrix([[1,2*I],[2,I],[2,-2*I]])/3
assert sp.simplify(V.adjoint()*V)==sp.eye(2)

def comps(n,k):
    if n==1:
        yield (k,)
    else:
        for j in range(k+1):
            for r in comps(n-1,k-j): yield (j,)+r

@lru_cache(None)
def kernel(p,q,v,w,adj):
    """Raw outgoing coefficient from the input monomial z^v w^w."""
    total=0
    for d in range(min(v,w)+1):
        u=p-v+d
        if u!=q-w+d or u<0:continue
        denom=fac(u)*fac(d)*fac(v-d)*fac(w-d)*rt**(1+u+v+w-d)
        total+=(-1)**(u if adj else d)*fac(v)*fac(w)/denom
    return sp.expand(total)

def local():
    tests=0
    for a,b in product(range(9),repeat=2):
        r=1+a-b
        u=2*kernel(r,1,a,b,False) if r>=0 else 0
        # L acting on a raw monomial returns u times the single-rail monomial.
        if (a,b) in ((0,0),(1,0),(0,1),(1,1)):
            assert u==[1,1/rt,1,0][[(0,0),(1,0),(0,1),(1,1)].index((a,b))]
        if u and a+b+abs(r-1)<4:
            assert a+b<=1 and sp.simplify(u*sp.sqrt(fac(r))-1)==0
        tests+=1
    print('local replacement',tests)

def univariate_inverse_times(det,K,order):
    a=list(map(sp.expand,det))
    res=[1/a[0]]
    for j in range(1,order+1):
        res.append(sp.expand(-sum(u*res[j-i] for i,u in enumerate(a[1:j+1],1))/a[0]))
    assert K==1
    return res

def times(a,b):
    return [sp.expand(sum(a[i]*b[j-i] for i in range(j+1))) for j in range(len(a))]

def pair():
    # Introduce t multiplying V. Expand in t on both sides through the stated order.
    n,m=2,3
    order=3
    x=sp.symbols('x:3')
    C=V[:2,:]
    D=sp.diag(rt,rt,1)
    E=sp.eye(3)[:,:2]
    t=sp.Symbol('t')
    den=sp.Poly((2*sp.eye(n)-t*C).det(),t)
    det_series=univariate_inverse_times([den.nth(j) for j in range(order+1)],1,order)
    T=[D*((V*C**(j-1)/2**j if j else sp.zeros(3,2))-E*C**j/2**(j+1)) for j in range(order+1)]
    cols=[sum(V[l,i]*x[l] for l in range(m)) for i in range(n)]
    # Direct finite sums of S^* on all intermediate occupations.
    inter=defaultdict(list)
    for j in range(order+1):
        for w in comps(n,j):
            a=sp.Poly(prod(c**d/fac(d) for c,d in zip(cols,w))/rt**(n+j),*x)
            for v,b in a.terms():
                inter[j,v[-1]].append((w,v,b))
    num=0
    for k in range(4):
        for q in comps(n,k):
            # Extract y first on the determinant/resolvent side.
            poly=det_series
            for i,d in enumerate(q):
                col=[sum(x[l]*T[j][l,i] for l in range(m)) for j in range(order+1)]
                for h in range(1,d+1):
                    poly=times(poly,[sp.expand(c/h) for c in col])
            for j in range(order+1):
                a=sp.Poly(poly[j],*x)
                for p in comps(m,k):
                    direct=sum(b*prod(kernel(p[l],q[l],v[l],w[l],True) for l in range(n))
                               for w,v,b in inter[j,p[-1]])
                    assert sp.expand(direct-a.coeff_monomial(p))==0
                    num+=1
    T=D*(V-E)*(2*sp.eye(2)-C).inv()
    G=(2*sp.eye(2)-C).inv()
    assert sp.simplify(sp.eye(2)-T.adjoint()*T-G.adjoint()*G)==sp.zeros(2)
    print('squeezed coefficients',num,'Gram identities',1)

def mask():
    count=0
    for q in product(range(8),repeat=4):
        # Binomial coefficients grouped by total order, including all cutoff choices.
        a=[1]
        for s in q:
            b=[1]+[(-1)**(j-1)*(j-1)*comb(s,j) for j in range(1,s+1)]
            c=[0]*(len(a)+len(b)-1)
            for i,u in enumerate(a):
                for l,v in enumerate(b):c[i+l]+=u*v
            a=c
        start=sum(z for z in q if z>1)
        assert sum(a[:start+1])==int(not start)
        assert not any(a[start+1:])
        count+=1
    print('hole cutoffs',count)

def decode():
    x=sp.symbols('x:3')
    ordinary=sp.Poly(prod(sum(V[j,i]*x[j] for j in range(3)) for i in range(2)),*x)
    def thin(w,counts,b,law):
        for y in product(*(range(z+1) for z in counts)):
            if any(y[i] and not counts[i] for i in range(2)): continue
            weight=prod(comb(z,v)*R(3,4)**v*R(1,4)**(z-v) for z,v in zip(counts,y))
            out=list(y)
            if b:
                for i in range(2):
                    if not counts[i]: out[i]=b[i]
            law[tuple(out)]+=w*weight
    direct=defaultdict(int)
    measured=defaultdict(int)
    encoded=[]
    for occ,c in ordinary.terms():
        d=c*sp.sqrt(prod(map(fac,occ)))
        thin(sp.expand(d*sp.conjugate(d)),occ,None,direct)
        encoded.append((tuple(max(0,occ[i]-1) for i in range(2))+(occ[2],),
                        tuple(int(occ[i]==0) for i in range(2)),d))
    for b in product((0,1),repeat=2):
        for rad in product((-1,1),repeat=2):
            # Gaussian monomials are multilinear. Independent uniform signs have
            # exactly the required mixed inner products on this subspace.
            amps=defaultdict(int)
            for p,q,c in encoded:
                amps[p]+=c*prod((2*(1-h)*z)**v for h,z,v in zip(b,rad,q))
            for p,d in amps.items():
                w=sp.expand(d*sp.conjugate(d)*3**sum(b)/64)
                counts=tuple(v+int(v>0) for v in p[:2])+(p[2],)
                thin(w,counts,b,measured)
    assert sum(direct.values())==1
    for a in direct.keys() | measured.keys():
        assert sp.expand(direct[a]-measured[a])==0
    print('decoded nonzero outcomes',sum(v!=0 for v in measured.values()))

if __name__=='__main__':
    local()
    pair()
    mask()
    decode()
