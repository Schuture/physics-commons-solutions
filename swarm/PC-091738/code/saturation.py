"""Independent small-size diagnostics for the threshold and charge inequalities.
Real arithmetic here is numerical. No fit or eigenvalue from this file is used
in any proof. The degree-four upper bound is applied only inside the promise.
"""
from itertools import combinations
from functools import lru_cache
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sl

if not __debug__:
    raise RuntimeError("Enable assertions")


def pattern(L,H,kind):
    n=L*H
    B=np.zeros((n,n))
    for j in range(n):
        x,y=j%L,j//L
        for k in (j+1,j+L):
            if k>=n or (k==j+1 and x==L-1):
                continue
            if kind=="flat":
                assert (L%2,H%2)==(0,0)
                w=1+((k==j+1 and y in (0,H-1) and x%2==0) or
                     (k==j+L and x in (0,L-1) and y%2==0))
            elif kind=="varied":
                w=1+((j+1)*(k+3)%9)/8
            else:
                w=1
            B[j,k]=B[k,j]=w
    if kind=="flat":
        assert np.all(B.sum(axis=0)==4)
    return B


def scalar(B):
    n=len(B)
    ev,evec=la.eigh(B)
    w=ev[-1]
    phi=abs(evec[:,-1])
    pi=phi**2
    E=np.diag(w*pi)-B*np.outer(phi,phi)
    V=np.diag(1+n*pi)-pi[None,:]-pi[:,None]
    lam=la.eigvalsh(E[:-1,:-1],V[:-1,:-1])[0]
    # Enumerate matchings by adding or skipping the first available vertex.
    @lru_cache(maxsize=None)
    def subsets(allowed):
        if not allowed:
            return frozenset({()})
        i=allowed[0]
        out=set(subsets(allowed[1:]))
        for j in allowed[1:]:
            if B[i,j]>0:
                for a in subsets(tuple(x for x in allowed[1:] if x!=j)):
                    out.add(tuple(sorted((i,j)+a)))
        return frozenset(out)
    kappa=1e3
    for m in subsets(tuple(range(n))):
        if not m or len(m)==n:
            continue
        r=sorted(set(range(n))-set(m))
        new=la.eigvalsh(B[np.ix_(r,r)])[-1]
        kappa=min(kappa,(w-new)/(len(m)//2))
    assert 0<2*lam<=kappa+1e-11
    return w,lam,kappa


def sector(B,q,down=None):
    n=len(B)
    d=q//2 if down is None else down
    u=q-d
    def masks(k):
        return [sum(1<<i for i in a) for a in combinations(range(n),k)]
    states=[a+(b<<n) for a in masks(u) for b in masks(d)]
    idx={v:i for i,v in enumerate(states)}
    D=np.array([(a&(a>>n)).bit_count() for a in states],dtype=float)
    I,J,Z=[],[],[]
    links=list(zip(*np.nonzero(np.triu(B,1))))
    for i,j in links:
        for h in (0,n):
            p=int(i)+h
            r=int(j)+h
            for k,a in enumerate(states):
                if (a>>p&1)==(a>>r&1):
                    continue
                inside=a & ((1<<r)-(1<<(p+1)))
                v=idx[a^(1<<p)^(1<<r)]
                I.append(k)
                J.append(v)
                Z.append((-1 if inside.bit_count()%2==0 else 1)*B[i,j])
    A=sp.csr_matrix((Z,(I,J)),shape=(len(idx),len(idx)))
    assert (A-A.T).nnz==0
    return A,D


def eigen(A,k):
    n=A.shape[0]
    if n<=400:
        arr=A.toarray() if sp.issparse(A) else np.column_stack([A@v for v in np.eye(n)])
        return la.eigvalsh(arr)[0]
    # A shift keeps the exact zero mode from being skipped by ARPACK.
    S=sl.LinearOperator((n,n),matvec=lambda v:A@v-.25*v,dtype=float)
    return .25+sl.eigsh(S,max(k,3),which="SA",return_eigenvectors=False,
                       tol=2e-12,v0=np.random.default_rng(4827).normal(size=n)).min()


def test(L,H,kind):
    B=pattern(L,H,kind)
    n=L*H
    w,lam,kappa=scalar(B)
    V,D=sector(B,n-1)
    U,Du=sector(B,n)
    p,q=np.where(D==0)[0],np.where(D!=0)[0]
    A=V+w*sp.eye(len(D),format="csr")
    e,X=la.eigh(A[p][:,p].toarray())
    assert abs(e[0])<1e-10 and e[1]>1e-6
    C=A[p][:,q]
    assert np.linalg.norm(C.T@X[:,0])<1e-8
    Y=X[:,1:]/np.sqrt(e[1:])
    Aq=A[q][:,q]
    G=D[q]**(-.5)
    # Negative of the critical repulsion matrix in the excited charge space.
    def op(x):
        v=G*x
        return G*(Aq@v-C.T@(Y@(Y.T@(C@v))))
    size=len(q)
    R=sl.LinearOperator((size,size),matvec=op,rmatvec=op,dtype=float)
    tc=-1/eigen(R,1)
    assert tc>0
    for factor in (.96,1.04):
        t=factor*tc
        shift=eigen(A+sp.diags(D/t),1)
        if factor<1:
            assert abs(shift)<1e-8
        else:
            assert shift<-1e-7
    # Check the law directly with two different physical scales.
    for t in [1/(6*max(B.sum(axis=1))),.002]:
        ee=eigen(V*t+sp.diags(D),1)
        nn=eigen(U*t+sp.diags(Du),1)
        cost=.5+ee-nn
        W=w*t
        off=cost-.5+W
        assert -4*W**2<off<min(6*n*W**2,11*W**1.5)
        assert (cost<(0.5-W/5) and
                cost>np.sqrt((.5-W)**2-2*W**2))
    print(f'{L}x{H} {kind:7} {w:.8f} {lam:.8f} {kappa:.8f} {tc:.8f}',flush=True)


if __name__=='__main__':
    print("grid type w lambda* kappa tc(before upper cutoff)")
    for L,H in ((2,2),(3,2),(4,2)):
        for kind in ['uniform','varied','flat']:
            if kind=='flat' and L%2:
                continue
            test(L,H,kind)

