"""One-sided predictor, two seminorm errors, and variable deletion minimizers.
Use a four-layer ladder and an inhomogeneous chain. Exact rational comparisons.
"""
from itertools import product
from functools import cache
from fractions import Fraction as F
from math import prod, isqrt
def sets(m):
    a=m
    while True:
        yield a
        if a==0: return
        a=(a-1)&m
def run(n,edges,S,A):
    V=2**n-1
    rows=[tuple(i for i in range(n) if (1<<i)&W) for W in range(V+1)]
    bonds=[((1<<i)|(1<<j),F(3+(i+j)%3,2)) for i,j in edges]
    @cache
    def data(W):
        z=F()
        values=[]
        for a in sets(W):
            v=tuple((1 if a&(1<<i) else -1) if W&(1<<i) else 0 for i in range(n))
            w=prod(q if a&e in (0,e) else 1/q for e,q in bonds if W&e==e)
            z+=w
            values.append((w,v))
        return z/2**len(rows[W]),values
    def dot(x,s):return sum(a*b for a,b in zip(x,s))
    @cache
    def G(W,f,p):
        r,v=data(W)
        return sum(w*dot(f,s)*dot(p,s) for w,s in v)/(r*2**len(rows[W]))
    @cache
    def J(f,p):
        r,v=data(V)
        return (3*G(V,f,p)*G(V,f,f)-sum(w*dot(p,s)*dot(f,s)**3 for w,s in v)/(r*2**n))/2
    @cache
    def internal(W):
        l=W&-W
        return data(W)[0]**2-sum(internal(C)*data(W^C)[0]**2 for C in sets(W) if C&l and C!=W)
    def escape(W,T,l):
        vals=[(C,internal(C)*data(W^C)[0]**2/data(W)[0]**2) for C in sets(W) if C&(1<<l)]
        assert all(q>=0 for C,q in vals) and sum(q for C,q in vals)==1
        return sum(q for C,q in vals if C&~T)
    def sqrtbound(x,u,v,t):
        # x <= sqrt(u)+ t*sqrt(v)
        r=x*x-u-t*t*v
        return r<=0 or r*r<=4*t*t*u*v
    B=V^S^A
    cnt=0
    for U,R in ((A,B),(B,A)):
        f=tuple(F((i+1)*(1<<i&U>0),n) for i in range(n))
        p=tuple(F(1,len(rows[R])) if 1<<i&R else F() for i in range(n))
        T=V^U
        assert G(V^S,f,f)==G(U,f,f)
        Wlist=list(U|a for a in sets(T))
        e=max(escape(W,T,l) for W in Wlist for l in rows[W&R])
        L=G(V,p,f)*J(f,p)
        H=G(V,p,p)*J(p,p)
        b=F(2,3)
        for j in range(17):
            v=b*F(j,16)
            u=tuple(x-v*y for x,y in zip(f,p))
            W=min(Wlist,key=lambda Z:G(Z,u,u))
            m=G(W,p,u)
            # m^2 <= sqrt(e)*(sqrt(L)+v^2 sqrt(H))
            assert sqrtbound(m*m,e*L,e*H,v*v)
            # The extra estimate for a shifted plane keeps the current mean
            # inside the first square root. Test the pointwise version here
            # with a positive multiplier 2 or 3 on each atom.
            for i in rows[R]:
                a=F(2+i%2)
                d=tuple(a*int(k==i) for k in range(n))
                residual=max(G(W,d,u),0)
                z=G(W,d,f)
                h=G(V,d,p)
                assert residual<=G(V,d,f) and z<=min(G(V,d,f),residual+v*h)
                ee=escape(W,T,i)*a*a if W&(1<<i) else F()
                assert sqrtbound(residual**2,ee*z*J(f,d),ee*h*J(p,d),v*v)
            cnt+=1
        y=2*b*G(V,f,p)-b*b*G(V,p,p) - (G(V,f,f)-G(U,f,f))
        assert sqrtbound((max(y,0)/(2*b))**2,e*L,e*H,b*b/3)
        print('deleted down to',bin(U),'max excursion',e,'integrated bound passed')
        # Y6. Each atom in a separate segment, both possible orderings.
        def upper(x):
            assert x>=0
            k=10**24
            return F(1+isqrt((x.numerator*k*k)//x.denominator),k) if x else F()
        for order in [rows[R],rows[R][::-1]]:
            y=F()
            q=tuple(F() for _ in range(n))
            for i in order:
                d=tuple(F(int(k==i)) for k in range(n))
                step=b*p[i]
                def current(t):
                    return tuple(a+t*step*c for a,c in zip(q,d))
                def endpoint(P):
                    u=tuple(x-z for x,z in zip(f,P))
                    return min(G(W,u,u) for W in Wlist)
                ee=max(escape(W,T,i) for W in Wlist if W&(1<<i))
                w=G(V,d,current(F(1,2)))
                # Simpson's rule is exact here (degree three).
                j=(J(q,d)+4*J(current(F(1,2)),d)+J(current(F(1)),d))/6
                h=z=G(V,d,f)
                for it in range(12):
                    h=min(z,upper(upper(ee*min(z,h+w)*J(f,d))+upper(ee*w*j)))
                assert endpoint(q)-endpoint(current(1))<=2*step*h
                for l in range(9):
                    r=current(F(l,8))
                    u=tuple(x-z for x,z in zip(f,r))
                    W=min(Wlist,key=lambda Z:G(Z,u,u))
                    residual=max(G(W,d,u),0)
                    assert G(W,d,f)<=residual+G(V,d,r)
                    assert sqrtbound(residual**2,ee*G(W,d,f)*J(f,d),ee*G(V,d,r)*J(r,d),1)
                y+=2*step*h
                q=current(1)
            assert G(U,f,f)-G(V,tuple(x-z for x,z in zip(f,q)),tuple(x-z for x,z in zip(f,q)))<=y
        print('ordered segments Y6 passed, both orders')
    print('n',n,'predictor derivative and positive-residual checks',cnt)
if __name__=='__main__':
    run(7,[(i,i+1) for i in range(6)],1<<3,7)
    run(8,[(i,i+1) for i in (0,2,4,6)]+[(i,i+2) for i in range(6)],12,3)
