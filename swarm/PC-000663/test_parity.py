"""Trace compression, conditional barriers, and the sparsification estimates."""
import numpy as np
from scipy.linalg import eigh,expm
from itertools import product
from test_chain import spins,hamiltonian,norm,hs
from test_patch import X,Y,Z,eye,inner,mag,support
from test_transport import embed,forward
from math import log,ceil,exp

def pauli(n,*sites):
    t=dict(sites); a=np.array([[1.]])
    for i in range(n): a=np.kron(a,t.get(i,eye))
    return a

def compression():
    # Two three-spin physical bridges and two additional factors rotated together.
    n=8
    C=lambda B:embed(B,0,n)
    rng=np.random.default_rng(3534)
    K=rng.normal(size=(4,4))
    U=expm(1.j*mag(K+K.T,2))
    t1=C(U@np.kron(Z,eye)@U.conj().T)@pauli(n,*[(i,Z) for i in range(2,5)])
    t2=C(U@np.kron(eye,Z)@U.conj().T)@pauli(n,*[(i,Z) for i in range(5,8)])
    I=np.eye(2**n)
    P=(I+t1)@(I+t2)/4
    Q=I-P
    assert norm(P@P-P)<1.e-10 and abs(np.trace(P)/len(P)-.25)<1.e-13
    assert norm(mag(P,n)-P)<1.e-11
    f=I-4*P
    # Test all one-body strings, and additional two-body strings with at most
    # one site in a bridge. Products of two never cover a bridge.
    S=[I]+[pauli(n,(i,x)) for i in range(n) for x in (X,Y,Z)]
    S+=[pauli(n,(0,x),(i,y)) for x,y in product([X,Y,Z],repeat=2) for i in (1,2,5)]
    S=np.array(S)
    A=S.reshape(len(S),-1)
    def coef(T): return (A.conj()@T.flatten())/len(P)
    assert np.max(abs(coef(f)))<1.e-10
    G=A.conj()@(Q@S@Q).reshape(len(S),-1).T/len(P)
    assert norm(G.imag)<1.e-10
    G=G.real
    assert norm(G-G.T)<1.e-11
    assert np.linalg.eigvalsh(G).min()>=.5-1.e-10
    R=mag(pauli(n,(1,X),(2,X))+.3*pauli(n,(2,Z))+.1*pauli(n,(0,Y),(5,Y)),n)
    correction=np.einsum("i,ijk->jk",np.linalg.solve(G,-coef(R).real),S)
    assert hs(correction)<=2.*hs(R)+1.e-10
    assert norm(mag(correction,n)-correction)<1.e-10
    D=R+Q@correction@Q
    assert np.max(abs(coef(D)))<1.e-10 and norm(D)>1.e-4
    assert norm(P@D-P@R)<1.e-10
    print("mask trace %.4f, minimum compression %.9f, largest low component %.3g"%
          (np.trace(P).real/len(P),np.linalg.eigvalsh(G).min(),np.max(abs(coef(D)))))

def split():
    # Imitate a nonlinear label for a middle region joining two end strips.
    n=6
    a,b,i,j,c,d=spins(n).T
    # On each end pair the individual charge is a sign conditional on center.
    total=a+a*b+i+j+c*d+d
    m=a*b+i+j+c*d
    op=np.diag(1-2*((m//2)%2))
    predicted=pauli(n,*[(k,Z) for k in range(n)])
    assert norm(op-predicted)<1.e-10
    rng=np.random.default_rng(228)
    A=rng.normal(size=(len(m),len(m)))
    L=np.where((m[:,None]==m)&(a[:,None]==a)&(d[:,None]==d),A+A.T,0.)
    assert np.max(abs(L))>1.
    assert norm(L@op-op@L)<1.e-11
    assert norm(L@np.diag(total)-np.diag(total)@L)<1.e-11
    print("split charge with conditional end values and bridge factors passed")

def sectors():
    # Test the two possible barrier locations. Exterior observables at 0 and 7.
    n=8; I=np.eye(2**n)
    H=hamiltonian(np.linspace(1.,6.,n))[0]
    V=sum(np.kron(a,a) for a in (X,Y,Z)).real/4
    P=(I+embed(Z,2,n))@(I+embed(Z,3,n))/4
    Q=I-P; F=I-4*P
    A=-sum(embed(V,k,n) for k in [1,2,3])
    B=-embed(V,5,n)
    C=Q@(embed(V,1,n)+embed(V,2,n)+embed(V,3,n))@Q
    K=H+A+C+F@B
    K1=H+A-3*B; K2=H+A+C+B
    assert norm(K-P@K1-Q@K2)<1.e-10
    assert norm(P@K-K@P)<1.e-10 and norm(mag(K,n)-K)<1.e-10
    O=embed(X,0,n); W=embed(X,7,n)
    a,a1,a2=map(forward,(K,K1,K2))
    z=0.
    for t in [.1,1.,9.,40.]:
        D=a(O,t)
        assert norm(D-P@a1(O,t)-Q@a2(O,t))<1.e-9
        assert support(D,range(7))<1.e-9
        assert norm(D@W-W@D)<1.e-9
        z=max(z,norm(a1(W,t)-a2(W,t)))
    assert z>.001
    print("conditional separation, distinct component evolutions %.6g"%z)

def scales():
    # Test logarithmic sizes using sample log W and fixed constants.
    K=100; s=1.e-11
    for logW in [1.e11,1.e12]:
        L=logW/(16*K); zeta=1.e-5
        b=L/4096
        power=b/(128*zeta)
        for k in [1000,2000,10000]:
            logd=k*log(2)
            N=32*int(logd/(32*16*zeta))
            D=6*N+8
            assert D<=7*N and N%32==0
            assert 8*zeta*N<=logd/2
            assert -b*N<=32*b-logd*b/(16*zeta)
            assert power*logd-b*N+logd<-logd
            assert -L*N/128+12*N*log(4)+L*D/4096< -b*N
            assert s*35*N*logW/6<L*N/(128*16)
    print("weighted perturbation and sparse trials estimates passed")

if __name__=='__main__':
    compression()
    split()
    sectors()
    scales()
