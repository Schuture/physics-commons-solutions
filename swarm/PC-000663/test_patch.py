"""Small matrix tests of an iid-preserving interaction modification.

Blocks have six physical spins plus two exterior spins. The threshold
parameters in the large-W proof are not needed to check the identities.
"""
from itertools import product
from math import exp
import numpy as np
from scipy.linalg import eigh
from test_chain import hamiltonian, spins, norm

eye,X,Y,Z=(np.array(x,dtype=complex) for x in ([[1,0],[0,1]],[[0,1],[1,0]],
               [[0,-1j],[1j,0]],[[1,0],[0,-1]]))
def tr(A): return np.trace(A)/len(A)
def inner(A,B): return np.vdot(A,B)/len(A)
def pe(A,keep,embed=True):
    # Partial trace off keep, returning a normalized conditional expectation.
    n=int(np.log2(len(A)))
    keep=tuple(sorted(keep)); gone=tuple(i for i in range(n) if i not in keep)
    order=keep+gone
    inds=list(order)+[i+n for i in order]
    k=2**len(keep); g=2**len(gone)
    M=A.reshape((2,)*2*n).transpose(inds).reshape(k,g,k,g)
    F=M.trace(axis1=1,axis2=3)/g
    if not embed: return F
    return np.kron(F,np.eye(g)).reshape((2,)*2*n).transpose(np.argsort(inds)).reshape(k*g,k*g)

def support(A,I):
    return norm(A-pe(A,I))

def local(A,n,l):
    return (sum(pe(A,range(i,i+l)) for i in range(n-l+1))
               -sum(pe(A,range(i,i+l-1)) for i in range(1,n-l+1)))

def gate(A,n,b):
    # Keep internal interactions missing the left or right end,
    # and only the two boundary terms in their respective strips.
    B=range(1,n+1); L=range(1,b+1); R=range(n+1-b,n+1)
    return (pe(A,range(1,n+1-b))+pe(A,range(1+b,n+1))-pe(A,range(1+b,n+1-b))
            +pe(A,range(0,b+1))-pe(A,L)+pe(A,range(n+1-b,n+2))-pe(A,R))

def mag(A,n):
    m=spins(n).sum(axis=1)
    return np.where(m[:,None]==m[None,:],A,0.)
def diag_norm(A): return np.max(abs(A-np.diag(np.diag(A))))
def patch(n=6,b=2):
    N=n+2
    h=np.array([7.,15.,-30.,65.,131.,-270.])
    W=max(abs(h))
    B=range(1,n+1)
    H=hamiltonian(np.r_[0.,h,0.])[0]
    total=spins(n).sum(axis=1)
    emb=lambda U: np.kron(eye,np.kron(U,eye))
    # Use eigenlabels near the original spin labels.
    HB=hamiltonian(h+2.*W)[0]
    vals,V=eigh(HB)
    al=np.argmax(abs(V),axis=1)
    assert len(set(al))==len(al)
    gap=np.min(np.diff(vals))
    V=V[:,al]; V=V*np.sign(np.diag(V))
    assert np.min(np.diag(V))>.94
    def basis(T):
        ev,U=eigh(HB+pe(T,B,False))
        U=U[:,al]
        ov=np.diag(V.T@U)
        assert np.min(abs(ov))>.99
        U=U*(ov.conj()/abs(ov))
        assert norm(U-V)<=4.*2**n*norm(T)/gap+1.e-10
        return emb(U)
    P=lambda A:local(A,N,2)
    D=lambda A:gate(A,n,b)
    F=lambda A:A-D(A)
    magN=lambda A:mag(A,N)
    x0=np.zeros_like(H)
    U=basis(x0)
    def step(T,report=False):
        x=basis(T)
        A=x.conj().T@(H+T)@x
        high=F(A)
        tmp=magN(x@high@x.conj().T)
        incr=P(tmp)
        if report:
            assert norm(P(incr)-incr)<1.e-10
            assert norm(D(high))<1.e-10
            assert abs(inner(A,high)-inner(high,high))<1.e-10
            assert norm(magN(incr)-incr)<1.e-10
            assert norm(P(magN(tmp))-magN(P(tmp)))<1.e-10
            assert norm(incr)<=norm(high)
            assert diag_norm(pe(A,B,False))<1.e-10
            print("internal physical gap %.8g removed norm %.8g short projection %.8g"%
                  (gap,norm(high),norm(incr)))
        return incr, T-tmp, x
    T=x0
    history=[]
    for k in range(12):
        Tnext,R,u=step(T,k==0)
        history.append(norm(Tnext-T))
        if history[-1]<1.e-11: break
        T=Tnext
    assert history[0]>1.e-10 and history[-1]<1.e-11
    assert norm(P(R))<5.e-10
    assert norm(R)>100*norm(P(R))
    assert norm(magN(R)-R)<1.e-10
    print("short coefficient feedback errors"," ".join("%.4g"%v for v in history))
    print("final correction %.6g remaining short norm %.6g"%(norm(R),norm(P(R))))
    # Verify the product of two suppressions in the projection onto a short Pauli string.
    XU=u.conj().T@(H+T)@u
    Q=F(XU)
    for a in range(N-1):
        OP=np.kron(np.eye(2**a),np.kron(np.kron(X,X)+np.kron(Y,Y),np.eye(2**(N-a-2))))
        YU=u.conj().T@OP@u
        assert abs(inner(OP,H+T-u@D(XU)@u.conj().T)-inner(F(YU),Q))<1.e-10
        assert abs(inner(YU,Q))<=norm(F(YU))*norm(Q)+1.e-10
    # Check central labels and the decomposition into commuting overlapping regions.
    A=u.conj().T@(H+R)@u
    assert norm(D(A)-A)<1.e-9
    for a in range(1+b,n+1-b):
        z=np.diag(spins(N)[:,a].astype(float))
        assert norm(A@z-z@A)<1.e-10
    left=pe(A,range(0,n+1-b)); right=A-left
    assert support(right,range(1+b,N))<1.e-9
    assert norm(right@left-left@right)<1.e-8
    m=u.conj().T@np.diag(spins(N).sum(axis=1))@u
    assert diag_norm(m)<1.e-10
    assert norm(D(m)-m)<1.e-10
    print("commutation, charge, and orthogonality checks passed")

def nonlinear_charge():
    # Simulate an eigenstate permutation changing the diagonal charge function.
    n=5; d=2**n
    tags=spins(n)
    charge=tags[:,0]+tags[:,1]*tags[:,2]+tags[:,2]+tags[:,3]*tags[:,2]+tags[:,4]
    assert np.array_equal(np.sort(charge),np.sort(tags.sum(axis=1)))
    x=np.kron(np.kron(X,X),np.eye(8))
    z=np.where(charge[:,None]==charge[None,:],x,0.)
    assert norm(z)>0.
    assert support(z,[0,1])>.2
    assert support(z,[0,1,2])<1.e-12
    assert norm(z@np.diag(tags[:,2])-np.diag(tags[:,2])@z)<1.e-12
    print("conditional-charge averaging preserves an overlapping classical center")

def support_arithmetic():
    # The abstract u-powers are tested for large log W without exponentiating.
    K=100.; s=1.e-10
    assert s/6<1/(16*K*128*16)
    assert 4/3-1/8>1 and 2/3-1/8>.5 and 2/3-.25-.125>0
    for n in [1024,1200,4000]:
        left=n//4
        ell=n//32
        assert left-ell>=n/8
        for length in range(1,ell+1):
            for start in [0,1,2,left,left+2,n+1-length,n+2-length]:
                covered=range(max(0,start-n//8),min(n+1,start+length-1+n//8)+1)
                if start==0: assert covered.stop<=left+1
                elif start+length-1==n+1: assert covered.start>=n+1-left
                else: assert covered.start>left or covered.stop<=n+1-left
    print("large-interval margins and support arithmetic passed")


def markers():
    rng=np.random.default_rng(89302)
    good=0
    for D in [3,5,13]:
        for _ in range(150):
            H=D*100; shift=12*D
            h=rng.uniform(-1.,1.,H+24*D+1)
            j=shift
            def marker(i):
                a=i-D+int(np.argmin(h[i-D:i+H+D]))
                return (a-i)%D==0 and i+D<=a<i+H-D
            cells=np.array([i for i in range(j-6*D,j+6*D+1) if marker(i)])
            assert np.all(np.diff(cells)>=D)
            a=j-8*D+int(np.argmin(h[j-8*D:j+H+8*D]))
            if j+8*D<=a<j+H-8*D:
                assert np.all(np.diff(cells)==D)
                assert len(cells)>=12
                left=cells[cells+D<=j].max()
                right=cells[cells>j].min()
                assert 3*D<=right+D-left<=5*D
                good+=1
    print("marker checks passed, synchronized samples",good,"of",450)

def stability():
    rng=np.random.default_rng(112)
    n=4
    h=np.array([2.,5.,13.,31.])
    A=hamiltonian(h)[0]
    B=rng.normal(size=A.shape)
    B=mag(B+B.T,n)
    B=B/norm(B)*.0004
    z=np.diag(spins(n)[:,1])
    def curve(H,t):
        e,U=eigh(H)
        c=((U.T@z@U)**2*np.sinc(t*(e[:,None]-e[None,:])/np.pi)).sum()/len(e)
        return float(c),min(np.diff(e))
    largest=0.
    for t in np.geomspace(.001,1.e14,70):
        v,g=curve(A,t); w,_=curve(A+B,t)
        error=abs(v-w)
        assert error<20*2**n*norm(B)/g
        largest=max(error,largest)
    print("uniform line-shape perturbation test, largest change %.6g"%largest)


if __name__=="__main__":
    markers()
    stability()
    support_arithmetic()
    nonlinear_charge()
    patch()

