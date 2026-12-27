"""Finite tests of the deterministic De Roeck--Hannani--Huveneers
arXiv:2612.37679v1 inputs. Exact rational pencil telescoping first, then
matrix unit restrictions and BCH. These tests do not verify infinite inductions.
"""
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.linalg import norm,expm,eigh
from test_chain import spins,hamiltonian,exchange

def rectangles():
    # Increment (a,b,x) contributes to D[u,v] iff a<=u, b<=v.
    rng=np.random.default_rng(31577)
    inc=[(a,b,Q(int(rng.integers(-15,15)),1000)) for a in range(6) for b in range(5)]
    inc.append((4,3,Q(11,900)))
    for base in [Q(7,5),Q(-1,2)]:
        def d(u,v):
            return base+sum(x for a,b,x in inc if a<=u and b<=v)
        full=[(0,0,1/d(0,0))]
        # The left increment may itself extend to the right.
        for a,b,x in inc:
            if a==0:
                if b:full.append((a,b,-x/d(0,b)/d(0,b-1)))
                continue
            full.append((a,b,-x/d(a,0)/d(a-1,0)))
            for c,s,y in inc:
                if not s or c>a:continue
                f=1/d(a,s)/d(a,s-1)/d(a-1,s)
                if c<a:f+=1/d(a,s-1)/d(a-1,s)/d(a-1,s-1)
                full.append((a,max(s,b),x*y*f))
        for u in range(6):
            for v in range(5):
                assert sum(x for a,b,x in full if a<=u and b<=v)==1/d(u,v)
    print("exact (8.11)-(8.16) with clipping and repeated terms passed")

def restricted_generators():
    n=6
    rng=np.random.default_rng(43)
    center=2
    # Flip two spins 10 -> 01 or the reverse. Terms can cross both edges.
    intervals=[(0,4),(1,5),(2,6),(0,6),(1,4),(2,4),(2,5),(1,6)]
    terms=[(a,b,rng.normal(size=2**(b-a))/50.) for a,b in intervals]
    h=np.array([-.3,.7,-1.5,3.2,.64,-.41])
    def run(lo,hi):
        r=hi-lo; N=2**r
        u,v=center-lo,hi-center-2
        s=spins(r)
        K=exchange(r,u)*.06
        d=s@h[lo:hi]/2
        pair=np.arange(N)^(3<<v)
        e=d.copy()
        left=[]
        for a,b,M in terms:
            if a>=lo and b<=hi:
                x=M[((np.arange(N)>>(hi-b))%(2**(b-a)))]
                e+=x
                left.append((max(center-a,0),max(b-center-2,0),x-x[pair]))
        gaps=np.zeros((u+1,v+1,N))
        for i in range(u+1):
            for j in range(v+1):
                gaps[i,j]=d-d[pair]+sum(x for a,b,x in left if a<=i and b<=j)
        # Safe even on equal-sign states that are not flipped by K.
        q=1/gaps[0,0]; D=gaps
        termsA=[(0,0,q)]
        for i,j,x in left:
            if i==0:
                if j:termsA.append((0,j,-x/D[0,j]/D[0,j-1]))
                continue
            termsA.append((i,j,-x/D[i,0]/D[i-1,0]))
            for a,b,y in left:
                if not b or a>i:continue
                f=1/D[i,b]/D[i,b-1]/D[i-1,b]
                if a<i:f+=1/D[i,b-1]/D[i-1,b]/D[i-1,b-1]
                termsA.append((i,max(j,b),x*y*f))
        A=K*sum(x for i,j,x in termsA)[:,None]
        H=np.diag(e)+K
        assert norm(A.T+A)<1.e-14
        assert norm(K+A@np.diag(e)-np.diag(e)@A)<1.e-14
        a=expm(A)
        t=a@H@a.T
        assert norm(np.linalg.eigvalsh(t)-np.linalg.eigvalsh(H))<1.e-12
        J=K; b=np.diag(e)
        for k in range(1,14):
            J=A@J-J@A
            b+=k/factorial(k+1)*J
        assert norm(t-b)<1.e-12
        return K,termsA,A
    K,termsA,U=run(0,n)
    for i in range(center+1):
        for j in range(center+2,n+1):
            A=run(i,j)[2]
            A0=K*sum(x for a,b,x in termsA if a<=center-i and b<=j-center-2)[:,None]
            assert norm(A0-np.kron(np.eye(1<<i),np.kron(A,np.eye(1<<(n-j)))))<1.e-14
    print("full and nine restricted cancellations, domains, spectra and (7.12) passed")

def metaspin():
    n=6
    rng=np.random.default_rng(872)
    B=hamiltonian(rng.normal(size=n))[0]
    # X exchange on J1=central pair only, J2 includes fixed neighbors,
    # H3 adds diagonal external terms. Remainder for H3 deliberately small.
    e=np.diag(B)
    H=np.diag(e)+exchange(n,2)
    T=np.eye(16)
    for s in range(2):
        for t in range(2):
            ids=[8*s+t+2*i for i in range(4)]
            rows=2*np.array(ids)
            _,u=eigh(H[np.ix_(rows,rows)])
            T[np.ix_(ids,ids)]=u
    U=np.kron(np.eye(2),np.kron(T,np.eye(2)))
    e=U.T@H@U
    assert norm(e-np.diag(np.diag(e)))<1.e-11
    # Intermediate column phases in (31) cancel from Q and leave
    # later extracted magnitudes invariant.
    P=np.kron(np.eye(2),np.kron(np.diag(np.exp(1j*rng.normal(size=16))),np.eye(2)))
    K=exchange(n,1)*.003
    V0=U
    V1=U@P
    T0=V0.conj().T@K@V0; T1=V1.conj().T@K@V1
    assert norm(abs(T0)-abs(T1))<1.e-14
    assert norm(V0@T0@V0.T-V1@T1@V1.conj().T)<1.e-14
    # Re-diagonalize the enclosing block, check eigenbasis consistency.
    _,a=eigh(V0.conj().T@(H+K)@V0)
    _,b=eigh(V1.conj().T@(H+K)@V1)
    assert norm(abs((V0@a).conj().T@(V1@b))-np.eye(64))<1.e-9
    print("controlled collar sectors, enclosing re-diagonalization and phase covariance passed")

if __name__=="__main__":
    rectangles()
    restricted_generators()
    metaspin()

