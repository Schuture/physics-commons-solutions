"""Exact arithmetic tests of the first spectator commutator and of the one-hole formula.
Raw polynomials in creation variables, so all square roots cancel.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
import sympy as sp
from math import factorial,prod

def check(n=4,m=6):
    g=[1+sp.I,2-sp.I,1+3*sp.I,3-2*sp.I,1,2*sp.I][:m]
    def w(p,q):return sp.expand(sp.conjugate(g[p])*g[q])
    O=range(n)
    def occ(B):
        return tuple(int(i in B) for i in range(m))
    def move(B,H,Q):
        return tuple(b-H.count(i)+Q.count(i) for i,b in enumerate(occ(B)))
    def coeff(H,Q):
        return sum((j+2)**2 for j in H)+(1+sp.I)*sum((j+1)**3 for j in Q)
    def K(B,j):
        out={}
        for H in combinations(sorted(B),j):
            for Q in combinations_with_replacement([i for i in range(m) if i not in H],j):
                # d_s includes the sqrt of the positive multiplicity factorial.
                out[move(B,H,Q)]=sp.Rational(1,prod(1+Q.count(i) for i in B))*coeff(H,Q)
        return out
    def act(col,exclude):
        out={}
        for state,x in col.items():
            for p,q in product(range(m),repeat=2):
                if not state[q]:continue
                C=list(state)
                C[p]+=1
                C[q]-=1
                out[tuple(C)]=out.get(tuple(C),0)+state[q]*w(p,q)*x
            out[state]=out.get(state,0)-x*sum(w(a,a) for a in exclude)
        return out
    def ip(a,b):
        return sp.expand(sum(sp.conjugate(a[x])*b[x]*prod(factorial(z) for z in x) for x in a.keys() & b.keys()))
    def comp(S,i,j,r):
        B=S|{i}
        D=S|{j}
        return ip(K(D,r),act({occ(B):1},S))-ip(act({occ(D):1},S),K(B,r))
    num=local=0
    for i,j,k in permutations(O,3):
        def d2(i,j,k):
            return sum((1+int(p==i))*sp.conjugate(coeff((j,k),(p,i)))*w(p,k)
                       for p in range(m) if p not in (j,k))
        a=sp.conjugate(coeff((k,),(i,)))*w(j,k)-coeff((k,),(j,))*w(k,i)
        for r,theo in [(1,a),(2,d2(i,j,k)-sp.conjugate(d2(j,i,k))),(3,0)]:
            for u in (0,1):
                S=(set(O)-{i,j,k}) if u else set()
                assert sp.expand(comp(S|{k},i,j,r)-comp(S,i,j,r)-theo)==0
                num+=1
    for b in range(1,n):
        for B in combinations(O,b):
            D=K(set(B),1)
            def val(i,k):
                return D[move(B,(i,),(k,))] if i!=k else 0
            for i in B:
                out=act(D,set(B)-{i})
                for j in set(O)-set(B):
                    rhs=sum(w(j,k)*(1+int(k in B))*val(i,k) for k in range(m))
                    rhs+=sum(w(l,i)*val(l,j) for l in B)-w(i,i)*val(i,j)
                    assert sp.expand(out[move(B,(i,),(j,))]-rhs)==0
                    local+=1
    print("commutator finite differences",num,"one-hole insertions",local)

if __name__=='__main__':check()
