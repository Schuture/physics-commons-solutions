"""Exact finite checks of the exchange sampler, including zero columns and
zero minors. No sampling noise or numerical eigenvalues enter the checks.
"""
from itertools import combinations
import sympy as sy

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(K):
    d=K.rows
    E=list(range(2*d))
    D=sy.eye(d).row_join(K)
    delta=sy.Rational(3,11)
    penalties=[sy.Rational(2+i,13+3*i) for i in range(d)]
    fields=[sy.Rational(3+i,4+2*i) for i in range(d)]
    lam=sy.Rational(5,3)
    def count(S,p):
        return int(p in S)+int(d+p in S)
    def t(S):
        return sy.S.One*sy.prod(penalties[p] for p in range(d) if count(S,p)==2)
    def z(S):
        return sy.S.One*sy.prod(fields[p%d] for p in S)
    bases={}
    for u in combinations(E,d):
        w=D[:,u].det()**2*delta**sum(i>=d for i in u)
        if w:
            bases[frozenset(u)]=w
    assert sum(bases.values())==(sy.eye(d)+delta*K*K.T).det()
    accepted=sum(w for S,w in bases.items() if all(count(S,i)==1 for i in range(d)))
    exact=sum(delta**k*K.extract(u,u).det()**2 for k in range(d+1)
              for u in combinations(range(d),k))
    assert accepted==exact
    u={}
    for S,v in bases.items():
        for k in range(d+1):
            for sub in combinations(S,k):
                R=frozenset(sub)
                u[R]=u.get(R,sy.S.Zero)+lam**k*z(R)*v
    B=list(bases)
    m=sy.Matrix([bases[S]*z(S)*t(S) for S in B])
    L=sy.zeros(len(B))
    for i,S in enumerate(B):
        for j in S:
            R=S-{j}
            possibles=[(k,z(A)*bases[A]) for k,A in enumerate(B) if R<=A]
            for k,val in possibles:
                prob=val/sum(a[1] for a in possibles)
                rate=t(R)/t(S)
                L[i,i]+=rate*prob
                L[i,k]-=rate*prob
    W=sy.diag(*m)
    assert W*L==L.T*W and L*sy.ones(len(B),1)==sy.zeros(len(B),1)
    # W L - W + m m^T/Z positive semidefinite is exactly Poincare.
    R=W*L-W+(m*m.T)/sum(m)
    assert all(v>=0 for v in (-R).charpoly().all_coeffs())
    # Check the unnormalized square identity as a full matrix identity
    # for all real f, with no symbolic choice of individual function values.
    Slist=list(u)
    n=len(u)
    V=sy.eye(n)
    lookup={S:V[i,:] for i,S in enumerate(Slist)}
    def val(S):
        return lookup.get(S,sy.zeros(1,n))
    weights=[u[S]*t(S) for S in Slist]
    left=sy.zeros(n)
    right=sy.zeros(n)
    for S,p in zip(Slist,weights):
        g={j:val(S|{j})-val(S-{j}) for j in E}
        a={j:u.get(S|{j},0)/u[S] for j in E if j not in S}
        b={j:t(S-{j})/t(S) for j in S}
        h=sum((b[j]*g[j] for j in b),sy.zeros(1,n))-sum((a[j]*g[j] for j in a),sy.zeros(1,n))
        left+=p*h.T*h
        for j in b:
            left-=p*b[j]*g[j].T*g[j]
            for k in b:
                w=b[j]*b[k]-(t(S-{j,k})/t(S) if j!=k else b[j])
                right+=p*w*g[j].T*g[k]
        for j in a:
            for k in a:
                h=u.get(S|{j,k},0) if j!=k else 0
                right+=p*(a[j]*a[k]-h/u[S])*g[j].T*g[k]
                if h:
                    c=val(S|{j,k})-val(S|{j})-val(S|{k})+val(S)
                    right+=h*t(S)*c.T*c
    assert left==right
    print('d, independent sets, bases, good mass:',d,n,len(B),accepted,flush=True)


if __name__=='__main__':
    check(sy.Matrix([[0,1],[3,0]]))
    check(sy.Matrix([[1,1,0],[0,2,0],[1,1,0]]))
    check(sy.Matrix([[2,-1,3],[-1,1,2],[1,0,2]]))

