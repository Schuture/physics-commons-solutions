"""Checks of removing one field coordinate from the probability argument."""
from itertools import product, combinations
from math import ceil
from collections import Counter
import numpy as np
from scipy.linalg import eig
from scipy.integrate import quad
from numpy.linalg import norm
import sympy as sp
from test_chain import spins, hamiltonian

def two_variables():
    x,u,y,z=sp.symbols('x u y z')
    # The x slopes may agree across groups. The u slopes distinguish all labels.
    A=sp.Matrix([[2*x+4*u+1,sp.Rational(1,4)],[sp.Rational(1,4),3*x+5*u+3]])
    B=sp.Matrix([[2*x-2*u+5,sp.Rational(1,7)],[sp.Rational(1,7),3*x-u+6]])
    def pair(C,D,same):
        def derivs(M):
            P=M.charpoly(y).as_expr()
            def ev(q):
                return sum((coef*M**k for k,coef in enumerate(sp.Poly(q,y).all_coeffs()[::-1])),
                           sp.zeros(M.rows)).subs(u,0)
            return ev(P.diff(u)),ev(P.diff(y))
        a,b=derivs(C); c,d=derivs(D)
        L=sp.kronecker_product(a,d)-sp.kronecker_product(b,c)
        F=sp.Poly((z*sp.eye(L.rows)+L).det(),z).coeff_monomial(z**C.rows if same else 1)
        def stuff(M):
            p=M.charpoly(y).as_expr().diff(y)
            for lam in M.eigenvals():
                yield lam.diff(u).subs(u,0),p.subs(y,lam).subs(u,0)
        rhs=sp.prod((dlam2-dlam1)*p1*p2 for i,(dlam1,p1) in enumerate(stuff(C))
                    for j,(dlam2,p2) in enumerate(stuff(D)) if not same or i!=j)
        at=sp.Rational(1,5)
        assert sp.simplify(rhs.subs(x,at)-F.subs(x,at))==0
        return sp.Poly(F,x)
    diag=lambda M:sp.diag(M[0,0],M[1,1])
    for same in [True,False]:
        F=pair(A,A if same else B,same)
        F0=pair(diag(A),diag(A if same else B),same)
        assert F.LC()==F0.LC()!=0 and F.degree()==F0.degree()==(4 if same else 8)
        print("anchored slope test, same group",same,"degree",F.degree(),"leading",F.LC())

def anchored_compression():
    theta=np.array([.371,.371013,.370911,.699,.6041])
    n=len(theta); s=spins(n); E=s@theta; v=2.**(-np.arange(n))
    W=1.e9; rho=W**(-1./3)
    H=hamiltonian(np.zeros(n))[0]/(2.*W*rho)
    order=np.argsort(E)
    groups=np.split(order,1+np.where(np.diff(E[order])>rho)[0])
    k=np.linalg.matrix_rank([z for z in product((-1,0,1),repeat=n) if abs(theta@z)<rho])
    assert max(map(len,groups))<=2**k
    assert max(map(len,groups))>=3
    res=0.; gap=10.
    for anchor in range(n):
        w=v.copy(); w[anchor]=0.
        fixed=s@w
        assert np.min(np.diff(np.sort(s@v)))>=2.**(-n)
        assert min(np.diff(np.sort(fixed)))==0.
        for G in groups:
            a=(E-min(E[G]))/rho
            if len(G)>1:
                gap=min(gap,min(np.diff(np.sort(fixed[G]))))
                assert gap>=2.**(-n)
            for x,u in [(0.,0.),(.003+.02j,.031),(.031j,.031j),(.031,-.031)]:
                bare=a+x*fixed+u*(s@v)
                M=np.diag(bare)+H
                e,U=eig(M)
                inc=(e.real>=-.5)&(e.real<=max(a[G])+.5)&(abs(e.imag)<=.5)
                Y=U[:,inc]
                assert Y.shape[1]==len(G)
                J=Y@np.linalg.inv(Y[G])
                T=M[G]@J
                assert norm(J,2)<2
                assert norm(T-np.diag(bare[G]),2)<=2*norm(H,2)
                res=max(res,norm(M@J-J@T,2))
    print("anchored level groups",dict(Counter(map(len,groups))),
          "rank",k,"min internal slope gap",gap,"residual %.4g"%res)
    assert res<1.e-8

def rank_minors():
    n=4
    vs=np.array([w for w in product((-1,0,1),repeat=n)
                 if any(w) and w[np.flatnonzero(w)[0]]==1],int)
    triples=np.array(list(combinations(vs,3)))
    mats=triples[np.linalg.matrix_rank(triples)==3]
    small=0
    for i in range(n):
        cut=np.delete(mats,i,axis=2)
        # Every rank-3 list leaves two free columns with a nonzero two-row minor.
        dets=np.stack([abs(np.linalg.det(cut[:,r,:][:,:,c]))
                       for r in combinations(range(3),2) for c in combinations(range(3),2)],axis=1)
        assert (dets.max(axis=1)>=.9999).all()
        small+=sum(dets.max(axis=1)<1.01)
    print("rank triples",len(mats),"anchored cases with best two-minor of size 1",small)

def fallback():
    # Take a one-sided physical collar of length ceil((1+beta)L).
    # If an active pinned singleton is far from J2, test in the inner part.
    count=0
    for L in [20.,31.45,38.,58.,98.,106.7,211.1]:
        width=ceil(1.89*L)
        for clip in [1,width//4,width//2,width,width+12,2*width]:
            # Distances from the last site of J2. The left exterior is symmetrical.
            for pin in range(1,clip+1):
                count+=1
                if pin<=L/2.:
                    right=min(clip,width)
                    assert pin<=right
                    if right<clip: assert right+1-pin>=L/2.
                else:
                    right=min(clip,ceil(L/4.))
                    assert pin-right>=L/5.
                    assert right>=L/5.
    print("buffer tests",count)
    alpha=1./37; K=100; a=1.e-8
    val,err=quad(lambda z:z**(-36*alpha),0.,1.)
    assert abs(val-37)<1.e-7 and alpha/2-6*K*a>0
    print("12-list exponent, inverse moment %.9g, margin %.9g"%(val,alpha/2-6*K*a))

if __name__=="__main__":
    two_variables()
    anchored_compression()
    rank_minors()
    fallback()

