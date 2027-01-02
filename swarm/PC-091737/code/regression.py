"""Exact finite regression checks using the polynomial (unnormalized) Fock basis."""
from collections import Counter
from math import factorial, prod, comb
from itertools import combinations_with_replacement, product
from sympy import QQ_I as G
from fractions import Fraction as Q

one, zero, im = G(1), G(0), G(0,1)
def bar(v):
    return G(v.x,-v.y)

def mag(v):
    return v*bar(v)

def rat(v):
    assert v.y==0
    return Q(int(v.x.numerator),int(v.x.denominator))

def put(target, key, val):
    z=target.get(key,zero)+val
    if z:
        target[key]=z
    else:
        target.pop(key,None)

def sumvec(*terms):
    result={}
    for scalar,vec in terms:
        for idx,val in vec.items():
            put(result,idx,scalar*val)
    return result

def fact(Y):
    return prod(factorial(c) for c in Counter(Y).values())

def merge(I,J):
    return tuple(sorted(I+J))

def ffall(Y,I):
    y=Counter(Y)
    return prod(factorial(n)*comb(y[i],n) for i,n in Counter(I).items())

def matrices():
    yield [[im**(i*a)/2 for a in range(3)] for i in range(4)]
    v=[one,im,2-im,one+im]
    yield [[(one if i==a else zero)-2*v[i]*bar(v[a])/sum(mag(x) for x in v)
            for a in range(3)] for i in range(4)]
    yield [[one if i==a else zero for a in range(3)] for i in range(4)]

def check(V):
    m=len(V)
    n=len(V[0])
    lists=[Y for j in range(n+1) for Y in combinations_with_replacement(range(m),j)]
    for a,b in product(range(n),repeat=2):
        assert sum(bar(r[a])*r[b] for r in V)==G(int(a==b))
    z=G(3)/4
    d=G(4)/5
    lam=z*d*d
    t=rat(lam*z)
    vac={((),0):one}
    def entity(X,plus):
        # H^* or H on the entire measured and spin space
        out={}
        for (Y,S),c in X.items():
            for i in (range(m) if plus else Y):
                J=merge(Y,(i,)) if plus else Y[:Y.index(i)]+Y[Y.index(i)+1:]
                for a in range(n):
                    if bool(S>>a&1)==plus: continue
                    put(out,(J,S^(1<<a)),c*(V[i][a] if plus else bar(V[i][a])))
        return out
    def expH(X,g,plus):
        out=X
        for r in range(1,n+1):
            X=sumvec((g/r,entity(X,plus)))
            out=sumvec((one,out),(one,X))
        return out
    def W(X):
        return sumvec((d**n,expH(expH(X,-lam,False),z,True)))
    psi=W(vac)
    # Independent direct repeated-row multiplication for each possible record.
    def holes(I):
        v={0:one}
        for i in I:
            u={}
            for S,x in v.items():
                for a in range(n):
                    if not S>>a&1:
                        put(u,S^(1<<a),x*V[i][a])
            v=u
        return v
    ph={I:holes(I) for I in lists}
    p={I:sum((rat(mag(x)) for x in v.values()),Q(0)) for I,v in ph.items()}
    law={}
    ps={}
    for Y,v in ph.items():
        law[Y]=t**len(Y)*(1-t)**(n-len(Y))*p[Y]/fact(Y)
        for S,x in v.items():
            ps[Y,S]=x*d**n*z**len(Y)/fact(Y)
    assert psi==ps and sum(law.values())==1
    # Construct the same law by thinning the complete photon list.
    for Y in lists:
        assert law[Y]==sum(p[J]/fact(J)*t**len(Y)*(1-t)**(n-len(Y))*ffall(J,Y)/fact(Y)
                           for J in lists if len(J)==n)
    step=0
    for I in lists:
        assert sum(law[Y]*ffall(Y,I) for Y in lists)==t**len(I)*p[I]
        for i in range(m):
            num=sum(law[Y]*ffall(Y,I)*p.get(merge(Y,(i,)),0)/p[Y] for Y in lists if p[Y])
            assert num==(1-t)*t**len(I)*p.get(merge(I,(i,)),0)
            step+=1
    # Check the conjugated projection on every measured and spin basis vector.
    def project(X):
        out={}
        for (I,S),c in X.items():
            v=ph[I]
            if S not in v: continue
            sc=c*bar(v[S])/sum(map(mag,v.values()))
            for T,x in v.items():
                put(out,(I,T),sc*x)
        return out
    def act(Y,spinvec,X,plus):
        out={}
        for (J,S),c in X.items():
            for T,x in spinvec.items():
                if (S&T)==(0 if plus else T):
                    put(out,(merge(Y,J),S^T),c*(x if plus else bar(x)))
        return out
    def rank(X,x,y):
        return act((),x,act((),y,X,False),True)
    def insert(i,X):
        out={}
        for (Y,S),c in X.items():
            put(out,(merge(Y,(i,)),S),c)
            for a in range(n):
                if S>>a&1:
                    put(out,(Y,S^(1<<a)),-z*bar(V[i][a])*c)
        return out
    count=null=forbid=traj=0
    h=[sum(map(mag,row)) for row in V]
    for I in lists:
        for S in range(1<<n):
            if S.bit_count()!=len(I):continue
            basis={(I,S):one}
            lowered=expH(basis,-lam,False)
            lhs=W(expH(project(lowered),lam,False))
            rhs={}
            for (J,T),val in lowered.items():
                if not ph[J].get(T):continue
                alpha=val*bar(ph[J][T])/sum(map(mag,ph[J].values()))
                for (Y,U),x in psi.items():
                    put(rhs,(Y,U),alpha*x*ffall(Y,J)/z**len(J))
            assert lhs==rhs
            count+=1
            # Two real directions in the orthogonal complement.
            for phase in [one,im]:
                perp=sumvec((phase,basis),(-phase,project(basis)))
                if not perp:continue
                x={T:c for (J,T),c in perp.items()}
                v=ph[I]
                if v:
                    assert not sum(bar(v.get(T,zero))*c for T,c in x.items())
                    q=sum(map(mag,v.values()))
                    raw=act((),v,psi,True)
                    test=sumvec((one/q,rank(raw,x,v)),(-one/q,rank(raw,v,x)))
                else:
                    forbid+=1
                    test=act((),x,psi,True)
                short={}
                # The missing-label formula of section 21 in list coordinates.
                # Hold the input monomial I fixed. Average all draws of the
                # unused labels with explicit inverse-probability weights.
                inner=test
                if all(h[w] for w in I):
                    for (J,T),val in inner.items():
                        b=len(J)
                        for a in range(len(I)+1):
                            for M in product(range(m),repeat=a):
                                if not Counter(M)<=Counter(I):continue
                                keep=tuple(sorted((Counter(I)-Counter(M)).elements()))
                                R=merge(keep,J)
                                draw=prod((h[w]/n for w in M),start=one)
                                inv=prod((G(n)/h[w] for w in M),start=one)
                                assert draw*inv==one
                                shuffle=prod(comb(l,Counter(J)[w]) for w,l in Counter(R).items())
                                # matrix action per ordered missing label
                                v0={T:val*fact(I)*fact(J)*inv}
                                for w in M:
                                    v1={}
                                    for U,value in v0.items():
                                        for d0 in range(n):
                                            if U>>d0&1:
                                                put(v1,U^(1<<d0),-z*bar(V[w][d0])*value)
                                    v0=v1
                                for U,value in v0.items():
                                    put(short,(R,U),value*draw*shuffle/(fact(R)*factorial(a)))
                for i in I:
                    test=insert(i,test)
                if all(h[w] for w in I):
                    assert test==short
                    traj+=1
                # Test separately on every real measured indicator.
                for Y in lists:
                    assert sum((bar(b)*psi.get((Y,T),zero) for (J,T),b in test.items() if Y==J),zero).x==0
                null+=1
    return step,count,null,forbid,traj

if __name__=="__main__":
    print("moment identities, projection vectors, skew-null vectors, forbidden cases, missing-label formulas")
    for V in matrices():
        print(*check(V))
