"""Exact checks for the marginal and Haar-complement formulas in section 32.
No dependence on the network or the supplied review.
"""
from math import comb,prod,factorial as fac
from itertools import permutations,product
from functools import lru_cache
import sympy as sp
from bath import occ,symaction,marginal,fact,sub,add,simp

def per(A):
    return sp.expand(sum(prod(A[i,j] for i,j in enumerate(p)) for p in permutations(range(A.rows))))
def zeros(A):
    assert A.applyfunc(simp).is_zero_matrix, A
def test():
    m,n,q=4,3,2
    i=sp.I
    v=sp.Matrix([1,i,2,1+i])
    w=sp.Matrix([2,-1+i,1-i,1])
    V=(sp.eye(m)-2*v*v.H/(v.H*v)[0])*(sp.eye(m)-2*w*w.H/(w.H*w)[0])
    V=V[:,:n].applyfunc(sp.expand)
    zeros(V.H*V-sp.eye(n))
    C=V[:q,:]; R=V[q:,:]; B=(C.H*C).applyfunc(simp)
    y=sp.symbols('y:4')
    U=sp.Matrix(y).reshape(2,2)
    z=sp.symbols('z:2')
    Z=sp.diag(*z)
    D=sp.diag(*sp.symbols('d:3'))
    a,b=sp.symbols('a b')
    raw=sp.Poly(per(sp.eye(n)-a*B+C.H*Z*C+b*R.H*U*R),*z,b,domain='EX')
    un=symaction(V,n)[:,occ(n,n).index((1,)*n)]
    counters=[0,0,0,0]
    for r in range(n+1):
        for x in occ(q,r):
            amps={p[q:]:c for p,c in zip(occ(m,n),un) if p[:q]==x}
            env=symaction(C*C.H,r)[occ(q,r).index(x),occ(q,r).index(x)]
            assert env>=simp(sum(v*sp.conjugate(v) for v in amps.values()))
            counters[0]+=1
            for k in range(n-r+1):
                coeff=raw.coeff_monomial(x+(k,))
                A=marginal(amps,m-q,n-r,k)
                target=symaction(U,k)
                assert sp.expand((A*target).trace()-coeff.subs(a,1))==0
                counters[1]+=1
                # Complementary Schmidt matrix on the squarefree subspace.
                l=k+r
                sf=[t for t in occ(n,l) if max(t)<=1]
                Q=sp.eye(n)-a*B
                G=sp.Matrix([[per(Q.extract([j for j,bj in enumerate(v) if not bj],
                                           [j for j,bj in enumerate(u) if not bj]))
                              for v in sf] for u in sf])
                split=sp.Matrix([[int(add(t,u)==s) for s in sf]
                            for t in occ(n,r) for u in occ(n,k)])/sp.sqrt(comb(l,k))
                H=sp.kronecker_product(symaction(C,r)[occ(q,r).index(x),:],symaction(R,k))*split
                assert sp.expand(comb(l,k)*(H*G*H.H*target).trace()-coeff)==0
                counters[2]+=H.rows*H.rows
    print('marginal envelopes, joint trace tests, compressed entries',*counters[:3])
    # Check the determinant draw before averaging, at a fixed complex D.
    d0=sp.diag(4,4*i,-4)
    T=sp.Matrix([[1,i],[-1,2]])
    F=(sp.eye(n)+(a*B-C.H*Z*C)*d0).applyfunc(sp.expand)
    f=F.det().expand()
    M=(R*d0*F.adjugate()*R.H).applyfunc(sp.expand)
    left=(sp.eye(n)+(a*B-C.H*Z*C-b*R.H*T*R)*d0).det()
    right=(f*sp.eye(m-q)-b*T*M).det()
    assert sp.expand(f*left-right)==0
    # Series in the diagonal variables, averaged with the exact analytic moments.
    H=(-a*B+C.H*Z*C+b*R.H*T*R).applyfunc(sp.expand)
    Dvars=[D[j,j] for j in range(n)]
    den=sp.Poly(1-(sp.eye(n)-H*D).det(),*Dvars,domain='EX')
    # Only squarefree terms have nonzero moment.
    terms=[(c,v) for c,v in den.terms() if max(c)==1]
    @lru_cache(None)
    def inv(state):
        if not any(state):return 1
        return sum(v*inv(sub(state,u)) for u,v in terms if min(sub(state,u))>=0)
    avg=sum(inv(r) for r in product([0,1],repeat=n))
    assert sp.expand(avg-per(sp.eye(n)+H))==0
    print('determinant factorizations, averaged monomials',1,len(sp.Poly(sp.expand(avg),*z,a,b).terms()))
    # Particle-hole bound by the compressed matrix on each fixed total.
    count=0
    for l in range(n+1):
        def act(matrix,states):
            return sp.Matrix([[sum(matrix[j,k] for j in range(n) for k in range(n) if t[k]
                      and all(r[h]==t[h]+int(h==j)-int(h==k) for h in range(n))) for t in states] for r in states])
        occs=[u for u in occ(n,n-l) if max(u)<=1]
        holes=[sub((1,)*n,u) for u in occs]
        diag=sp.diag(*(sum(B[j,j]*u[j] for j in range(n)) for u in holes))
        zeros(act(B,occs)-B.trace()*sp.eye(len(occs))-act(B.T,holes)+2*diag)
        count+=len(holes)**2
    print('hole entries',count)
if __name__=='__main__':test()
