"""Finite-torus formulas for spin dephasing and local lower bounds."""
import numpy as np
from scipy.linalg import eigh
from test_chain import spins,hamiltonian,exchange,hs,norm
from itertools import product

def basis(h,balanced=True):
    n=len(h); H=hamiltonian(h)[0]
    S=spins(n); Q=np.where(S.sum(axis=1)==0)[0] if balanced else np.arange(len(S))
    E,U=eigh(H[np.ix_(Q,Q)])
    Z=[np.diag(v[Q].astype(float)) for v in S.T]
    return E,U,H[np.ix_(Q,Q)],Z,Q

def correlation(E,A,B):
    N=len(A)
    G=E[:,None]-E[None,:]
    X=np.sort(G[~np.eye(len(E),dtype=bool)])
    gap=np.min(np.diff(X))
    assert gap>1.e-11
    n=np.diag(A); m=np.diag(B)
    v=1-n*n; w=1-m*m
    R=np.diag(n); Q=np.diag(m)
    F=2*v@w/N+hs(R@B-B@R)**2+hs(Q@A-A@Q)**2
    S=hs(R@B-B@R)**2+2*(np.sum(abs(A)**2*(1-np.outer(m,m)))
                                -np.sum(n*n*w))/N
    assert abs(F-S)<1.e-12
    assert F>=2*v@w/N-1.e-13
    assert F<=4+1.e-11
    return F

def tests():
    rng=np.random.default_rng(2041)
    mn=1.
    for n in [4,6,8]:
        h=rng.uniform(-4,4,n)
        E,U,H,Z,Q=basis(h)
        for i in range(n):
            for r in [i-1,i+1]:
                if r<0 or r>=n: continue
                V=exchange(n,min(i,r))[np.ix_(Q,Q)]
                V=V@Z[i]-Z[i]@V
                u=2*i-r
                R=np.eye(len(E))
                if 0<=u<n: R=(np.eye(len(E))+Z[r]@Z[u])/2
                Y=V@R
                P=np.diag((np.diag(R)>0)*(np.diag(Z[i])!=np.diag(Z[r]))).astype(float)
                A=H@Z[i]-Z[i]@H
                assert norm(A.T@Y-P)<1.e-10
                assert norm(H@Y-Y@H)<=6+abs(h[i]-h[r])
                D=np.diag(U.T@Z[i]@U)
                p=np.diag(U.T@P@U)
                assert min((1-D*D)-(p/(6+abs(h[i]-h[r])))**2)>-1.e-11
        i,j=1,n-2
        A=U.T@Z[i]@U; B=U.T@Z[j]@U
        R=correlation(E,A,B)
        if n>=6:
            p=(Z[i-1]-Z[i])@(Z[i+1]-Z[i])/4
            q=(Z[j-1]-Z[j])@(Z[j+1]-Z[j])/4
            p1=np.diag(U.T@p@U); p2=np.diag(U.T@q@U)
            m=np.trace(p@q)/len(E)
            assert m>=2**-6
            assert np.mean((p1*p2)**2)>=m**4-1.e-12
            low=2*m**4/((6+abs(h[i]-h[i-1]))*(6+abs(h[j]-h[j+1])))**2
            assert R>=low
            mn=min(mn,low/R)
        if n==4:
            M=5
            roots=np.exp(2j*np.pi*np.arange(M)/M)
            total=0.; mean=0.; last=None
            for line in product(roots,repeat=len(E)-1):
                f=np.array((1.,*line))
                Zt=f[:,None]*f.conj()[None,:]*A
                r=hs(Zt@B-B@Zt)**2
                p=np.vdot(Zt,A).real/len(E)
                total+=r; mean+=p
                if last is not None:
                    altered=f.copy(); altered[2]*=roots[1]
                    X=altered[:,None]*altered.conj()[None,:]*A
                    assert abs(hs(X@B-B@X)**2-r)<=16/len(E)+1.e-11
                last=f
            assert abs(total/M**(len(E)-1)-R)<1.e-10
            assert abs(mean/M**(len(E)-1)-np.mean(np.diag(A)**2))<1.e-10
        print("balanced size %d, longitudinal plateau %.8g"%(n,R))
    print("spin-current column inequalities and product lower bound passed, min ratio %.6g"%mn)

def operator_stability():
    rng=np.random.default_rng(65)
    for n in [4,6]:
        E,U,H,Z,Q=basis(rng.uniform(-5,5,n))
        D=np.diag(E)
        v=U.T@Z[0]@U; diag=np.diag(np.diag(v)); Y=(v-diag)/(E[:,None]-E[None,:]+np.eye(len(E)))
        for b in [1.e-6,.02,.7]:
            M=rng.normal(size=D.shape); M=(M+M.T)/2.
            M=b*M/norm(M)
            e,R=eigh(D+M)
            O=R@np.diag(np.diag(R.T@v@R))@R.T
            z=np.diag(diag); w=(E[:,None]-E[None,:])
            t=np.sum((z[:,None]-z[None,:])**2*np.minimum(1.,(2*b/(abs(w)+np.eye(len(E))))**2))/len(E)
            assert hs(O-diag)<=np.sqrt(t)+2*b*hs(Y)+1.e-10
    print("pinched operator comparison passed")

if __name__=='__main__':
    tests()
    operator_stability()
