"""Checks for the local level-spacing and directional slope estimates.

The contour projection is evaluated with finite-dimensional eigenvectors here,
not by discretizing a contour. Polynomial identities also tested over rationals.
The proofs in the text are analytic. No floating-point output is a certificate.
"""
from itertools import product
from math import comb, factorial, log, exp, pi
import numpy as np
import sympy as sp
from numpy.linalg import norm, solve
from scipy.linalg import eigh, eig
from test_chain import hamiltonian, spins

def det_pair_check():
    y,x,z=sp.symbols('y x z')
    D=sp.diag(2*x+1,3*x+4)
    D[0,1]=D[1,0]=sp.Rational(1,7)
    T=sp.diag(-4*x+1,5*x+2)
    T[0,1]=T[1,0]=sp.Rational(1,5)
    def matrices(M):
        p=M.charpoly(y).as_expr()
        def f(p):
            return sum((a*M**k for k,a in enumerate(sp.Poly(p,y).all_coeffs()[::-1])),sp.zeros(M.rows))
        A,B=f(p.diff(x)),f(p.diff(y))
        return A,B
    def pair(M,N,same):
        A,B=matrices(M); C,E=matrices(N)
        H=sp.kronecker_product(A,E)-sp.kronecker_product(B,C)
        return sp.Poly((H+z*sp.eye(H.rows)).det(),z).coeff_monomial(z**M.rows if same else 1).expand()
    for same in (False, True):
        F=pair(D,D if same else T,same)
        order=4 if same else 8
        F0=pair(sp.diag(2*x+1,3*x+4),sp.diag(2*x+1,3*x+4) if same else sp.diag(-4*x+1,5*x+2),same)
        leading=sp.Poly(F0,x).LC()
        assert F!=F0 and sp.degree(F,x)==sp.degree(F0,x)==order
        assert sp.Poly(F,x).LC()==leading
        print("exact pair polynomial, same group",same,"degree",order,"leading",leading)
        for a in [sp.Rational(1,3),sp.Rational(5,7)]:
            def eigenstuff(M):
                arr=[]
                for v in M.eigenvals():
                    dp=sp.diff(M.charpoly(y).as_expr(),y).subs(y,v)
                    arr.append((v.diff(x).subs(x,a),dp.subs(x,a)))
                return arr
            first=eigenstuff(D); second=first if same else eigenstuff(T)
            rhs=sp.prod((vj-vi)*pii*pjj for i,(vi,pii) in enumerate(first)
                        for j,(vj,pjj) in enumerate(second) if not same or i!=j)
            assert sp.simplify(rhs-F.subs(x,a))==0
    print("evaluated tensor determinant products agree over algebraic numbers")

def group_check(n=5):
    # A small exchange splitting along nearly equal adjacent fields.
    theta=np.array([.236,.23617,.562,.5607,.7863])
    W=1.e8
    rho=W**(-1/3)
    direction=2.**(-np.arange(n))
    s=spins(n)
    exchange=hamiltonian(np.zeros(n))[0]/W
    e=s@theta
    slopes=s@direction
    assert max(abs(slopes))<=2 and np.min(np.diff(np.sort(slopes)))>=2.**(-n)
    perm=np.argsort(e)
    groups=np.split(perm,1+np.where(np.diff(e[perm])>rho)[0])
    edges=np.array([v for v in product([-1,0,1],repeat=n) if abs(theta@v)<=rho])
    k=np.linalg.matrix_rank(edges)
    R=2**k
    assert max(map(len,groups))<=R
    print("n",n,"rank",k,"group bound",R,"group sizes",list(map(len,groups)))
    err,errp,dist=0.,0.,0.
    for I in groups:
        # Compression in a fixed, generally nonorthonormal frame.
        c=min(e[I]); a=(e-c)/rho
        bmax=max(a[I])
        assert bmax<=len(I)-1+1.e-10
        for t in [0.,.007,-.015,.03j,.02-.026j,.061j,.0625]:
            M=np.diag(a+slopes*t)+exchange/rho
            w,Y=eig(M)
            inc=(w.real>=-.5)&(w.real<=bmax+.5)&(np.abs(w.imag)<=.5)
            assert sum(inc)==len(I)
            right=Y[:,inc]; left=np.linalg.inv(Y)[inc]
            P=right@left
            P0=np.diag(np.isin(np.arange(len(e)),I).astype(float))
            assert norm(P@P-P,2)<1.e-10
            ratio=norm(P-P0,2)/(len(I)*norm(exchange,2)/rho)
            assert ratio<10
            errp=max(errp,ratio)
            J=P[:,I]@np.linalg.inv(P[np.ix_(I,I)])
            assert norm(J,2)<2
            T=M[I]@J
            residual=norm(M@J-J@T,2)
            assert residual<1.e-9
            r=norm(T-np.diag((a+slopes*t)[I]),2)/(2*norm(exchange,2)/rho)
            assert r<1.001
            err=max(err,r); dist=max(dist,residual)
        # Exercise the contour resolvent and the preferred eigenvalue labels.
        gamma=-.5+np.linspace(0,1,19)*(1+bmax)+.5j
        gamma=np.r_[gamma,gamma.conjugate(),-.5+1j*np.linspace(-.5,.5,19),
                    bmax+.5+1j*np.linspace(-.5,.5,19)]
        for z in gamma:
            M=np.diag(a+slopes*(.0625j))+exchange/rho
            assert norm(np.linalg.inv(z*np.eye(len(e))-M),2)<3.
    print("max normalized projection change %.5g compression ratio %.5g intertwining residual %.4g"%
          (errp,err,dist))
    return theta, direction, exchange

def check_secants(theta,v,V):
    s=spins(len(theta)); D=np.diag(s@v)
    f=lambda t:np.diag(s@(theta+t*v))+V
    E,U=eigh(f(0.))
    slopes=np.diag(U.T@D@U)
    gaps=np.diff(E); g=min(gaps)
    # Use secants in an interval containing missing points.
    delta=g/20.
    grid=np.array([-.22,-.1,.00001,.36,.39])*delta
    vals=[eigh(f(x)) for x in grid]
    maxerr=0.
    for t,(e,u) in zip(grid,vals):
        for r,(w,y) in zip(grid,vals):
            if t==r: continue
            change=abs(np.diag(u.T@D@u)-np.diag(y.T@D@y)).max()
            ratio=change/(64.*abs(t-r)/g)
            maxerr=max(maxerr,ratio)
            assert ratio<1
            peak=np.max([norm(np.outer(u[:,i],u[:,i])-np.outer(y[:,i],y[:,i]),2)
                         for i in range(len(e))])
            assert peak<8*abs(t-r)/g
            # Add a small noncommuting omitted term, compare ordered energies.
            Q=lambda x: ((g/12.)*np.cos(x)*V/norm(V,2))
            e1=eigh(f(t)-Q(t),eigvals_only=True); w1=eigh(f(r)-Q(r),eigvals_only=True)
            ch=np.max(abs((e1-e)-(w1-w)))
            assert ch<=(1+g/12.)*16.*abs(t-r)
    assert min(np.diff(np.sort(slopes)))>=0
    print("eigenvalue slope-variation ratio %.5g, label/gap checks passed"%maxerr)

def sublevels():
    rng=np.random.default_rng(871)
    grid=np.linspace(-1,1,40001)
    best=0.
    for d in range(1,9):
        for _ in range(10):
            x=rng.uniform(-.5,.5,size=d)
            f=np.prod(grid[:,None]-x,axis=1)
            for eta in [1.e-5, .02, .003, .3]:
                good=np.nonzero(abs(f)<eta)[0]
                measure=max(0.,(len(good)-2*d)*2/(len(grid)-1))
                bound=4*d*eta**(1./d)
                best=max(best,measure/bound)
                assert measure<=bound
    print("grid sublevel max fraction of divided difference bound %.5g"%best)

def rank_probability():
    n=4
    v=np.array([x for x in product([-1,0,1],repeat=n) if any(x) and x[np.flatnonzero(x)[0]]==1])
    total=30000; q=.008
    rng=np.random.default_rng(5463)
    h=rng.random((total,n))
    masks=abs(h@v.T)<q
    count=int((masks.sum(axis=1)>=3).sum())
    # Measure independent triples only. Some samples have three small but
    # dependent directions, which must not be counted as three conditions.
    independent=sum(np.linalg.matrix_rank(v[row])>=3 for row in masks if row.sum()>=3)
    assert independent<count
    assert independent/total<comb(len(v),3)*(2*q)**3
    print("3 short combinations",count,"independent triples",independent,"of",total)

if __name__=="__main__":
    det_pair_check()
    check_secants(*group_check())
    sublevels()
    rank_probability()

