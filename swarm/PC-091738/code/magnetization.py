"""Diagnostics for Sect. 15.1 using a pinned kinetic Green function.
Critical hoppings here are numerical, before imposing the upper cutoff.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
import scipy.linalg as la
from saturation import pattern, sector, eigen
from math import log
from argparse import ArgumentParser


def test(L,H,kind,j):
    n=L*H
    B=pattern(L,H,kind)
    if kind=="periodic":
        assert L==H and L>=4 and L%2==0
        for i in range(L):
            a,b=L*i,L*i+L-1
            B[a,b]=B[b,a]=1
            a,b=i,L*(H-1)+i
            B[a,b]=B[b,a]=1
        assert np.all(B.sum(axis=1)==4)
    w=la.eigvalsh(B)[-1]
    V,D=sector(B,n-1,down=j)
    A=V+w*sp.eye(len(D),format="csr")
    p,q=np.where(D==0)[0],np.where(D>0)[0]
    # The symmetric state spans the kernel of the kinetic form in this sector.
    # We may fix one amplitude to zero since this state also annihilates C*.
    p=p[:-1]
    G=D[q]**(-.5)
    P=A[p][:,p].tocsc()
    solver=sl.splu(P)
    W=sp.diags(G)
    C=A[p][:,q]@W
    Ct=C.T.tocsr()
    F=W@A[q][:,q]@W
    R=sl.LinearOperator(F.shape,matvec=lambda z:F@z-Ct@solver.solve(C@z),dtype=float)
    tc=-1/eigen(R,2)
    assert tc>0
    # Test both signs by the unreduced matrix for smaller sizes.
    if len(D)<5000:
        for t in (.95*tc,1.05*tc):
            dE=t*eigen(A+sp.diags(D/t),2)
            assert dE>=-128*B.max()**2*j*t*t-1e-10
            assert abs(dE)<1e-10 if t<tc else dE<-1e-9
    scale=n**3 if kind=="uniform" else n*j*(1+log(n/j))
    print(f"{L}x{H} {kind:9s} j={j} states={len(D)}  t={tc:.10f}  scaled={tc*scale:.8f}",flush=True)
    return tc


if __name__=="__main__":
    a=ArgumentParser()
    a.add_argument("--extend",action="store_true")
    args=a.parse_args()
    for L,H in ((3,2),(4,2),(4,4),(6,6)):
        for kind in ['uniform','flat','periodic']:
            if kind=='flat' and L%2 or kind=='periodic' and L!=H:
                continue
            js=L*H//2-1 if H==2 else (2 if H==4 and args.extend else 1)
            tc=10
            for j in range(1,js+1):
                out=test(L,H,kind,j)
                assert out<=tc+1e-8
                tc=out

