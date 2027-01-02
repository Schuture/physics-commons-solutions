"""Exact local ensemble checks. No numeric sampling and no eigensolvers."""
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod
from collections import Counter
import sympy as s
Q=s.Rational
def clean(X): return X.applyfunc(s.cancel)
def gate(d,seed):
    if seed==0:return s.eye(d)
    H=s.zeros(d)
    for i in range(d):
        for j in range(i,d):
            a=(seed*7+2*i+j)%5-2
            b=(seed*11+3*j-i)%7-3
            x=s.I*b+(a if i!=j else 0)
            H[i,j]=x
            H[j,i]=-s.conjugate(x)
    U=clean((s.eye(d)-H)*(s.eye(d)+H).inv())
    assert clean(U.H*U)==s.eye(d)
    return U

def lift(U,r,b):
    d=U.rows
    rows=list(combinations_with_replacement(range(d),b))
    f=[prod(factorial(n) for n in Counter(row).values()) for row in rows]
    metric=s.diag(*f)
    W=clean(s.Matrix([[sum(prod(U[i,j] for i,j in zip(row,order)) for order in permutations(cols))/ff
                  for cols in combinations(range(r),b)] for row,ff in zip(rows,f)]))
    assert clean(W.H*metric*W)==s.eye(W.cols)
    return rows,metric,W

def norm(u): return s.cancel((u.H*u)[0])
def proj(u): return clean(u*u.H/norm(u))
def orth_complement(first,d):
    vectors=first[:]
    for v in s.eye(d).columnspace():
        if len(vectors)==d:break
        for u in vectors: v=clean(v-u*(u.H*v)[0]/norm(u))
        if norm(v):vectors.append(v)
    assert len(vectors)==d
    return vectors
def rate(U,r,b):
    rows,M,W=lift(U,r,b)
    n=W.cols
    def amplitude_probabilities(u):
        return [s.cancel(v*s.conjugate(v)*M[j,j]/norm(u)) for j,v in enumerate(clean(W*u))]
    def bases():
        if r==3 and b==1:
            yield s.Integer(1),W.H.columnspace()
        elif r==2 and b==1:
            for i in range(3):
                u=W[i,:].nullspace()[0]
                yield s.cancel(U[i,2]*s.conjugate(U[i,2])),orth_complement([u],n)
        elif r==3 and b==2:
            double=[W[rows.index((i,i)),:] for i in range(3)]
            for i,j in combinations(range(3),2):
                v=s.Matrix.vstack(double[i],double[j]).nullspace()[0]
                x=sum(p for row,p in zip(rows,amplitude_probabilities(v)) if row.count(i)==1)
                for first,p in ((i,1-x),(j,x)):
                    u=double[first].H
                    assert s.cancel((v.H*u)[0])==0
                    yield p/3,orth_complement([v,u] if norm(u) else [v],n)
        else:
            yield s.Integer(1),s.eye(n).columnspace()
    rates=[Q(0)]*3
    state=s.zeros(n)
    for p,basis in bases():
        state+=p*sum((proj(u) for u in basis),s.zeros(n))
        for u in basis:
            ps=amplitude_probabilities(u)
            assert sum(ps)==1
            occ=[[row.count(i) for i in range(3)] for row in rows]
            support=[x for x,z in zip(occ,ps) if z]
            for i in range(3):
                for x,z in zip(occ,ps):
                    if z and x[i]<max(y[i] for y in support):
                        rates[i]+=p*z*sum(x[j]>min(y[j] for y in support) for j in range(3) if j!=i)
    assert clean(state)==s.eye(n)
    if (r,b)==(2,2):
        assert all(a<=1+s.cancel(U[i,2]*s.conjugate(U[i,2])) for i,a in enumerate(rates))
    assert max(rates)<={(1,1):1,(2,1):1,(2,2):2,(3,1):0,(3,2):Q(7,2),(3,3):2}[r,b]
    return max(rates)
def verify_chain(U,r,b):
    d=U.rows
    rows,M,W=lift(U,r,b)
    F=clean(W*W.H*M)
    D=F.rows
    # Restricted column combinations must vanish on every ineligible row.
    P={}
    total=s.zeros(D)
    scores=[0]*d
    for k in range(b,d+1):
        for S in combinations(range(d),k):
            bad=[j for j,row in enumerate(rows) if len(set(row))!=b or not set(row)<=set(S)]
            basis=W[bad,:].nullspace() if bad else s.eye(W.cols).columnspace()
            F_S=s.zeros(D)
            if basis:
                X=clean(W*s.Matrix.hstack(*basis))
                F_S=clean(X*clean(X.H*M*X).inv()*X.H*M)
            assert comb(k,b)-F_S.trace()<=(d-r)*comb(k,b-1)+d*(comb(k,b-2) if b>=2 else 0)
            P[S]=F_S
            diff=F_S
            if k>b:
                diff=F_S-sum((P[T] for T in combinations(S,k-1)),s.zeros(D))/(k-b)
            # A rational PSD certificate by successive diagonal pivots.
            Y=clean(M*diff)
            while Y!=s.zeros(D):
                assert clean(Y-Y.H)==s.zeros(D)
                pivot=next(i for i in range(D) if Y[i,i]!=0)
                assert Y[pivot,pivot]>0
                Y=clean(Y-Y[:,pivot]*Y[pivot,:]/Y[pivot,pivot])
            Z=Q(comb(d,b),comb(k,b)*comb(d,k))*diff
            total+=Z
            for i in S:scores[i]+=Z.trace()
    rem=F-P[tuple(range(d))]
    assert clean(total+rem-F)==s.zeros(D)
    bound=Q(b,d)+sum(min(1,Q((d-r)*b,t)+Q(d*b*(b-1),t*(t+1))) for t in range(1,d-b+1))/d
    for i in range(d):
        score=(scores[i]+rem.trace())/comb(r,b)
        omission=sum(Q(P[S].trace(),comb(len(S),b)*comb(d-1,len(S))) for S in P if i not in S)
        assert score==1-Q(comb(d,b),d*comb(r,b))*omission
        assert score<=bound
    return len(P)
if __name__=='__main__':
    tested=0
    for seed in range(6):
        U=gate(3,seed)
        for r in range(1,4):
            for b in range(1,r+1):
                rate(U,r,b)
                tested+=1
    print('cubic gates: exact reconstruction and rate bounds for',tested,'sectors')
    cases=[(3,3,1,2),(4,4,2,1),(4,3,2,2),(5,5,2,1),(5,5,3,0)]
    num=sum(verify_chain(gate(d,j),r,b) for d,r,b,j in cases)
    print('nested subsets:',len(cases),'sectors and',num,'positive differences checked')
