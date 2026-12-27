"""Cut test for a two-component conserved quantity. All tolerances numerical."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from itertools import product
from test_chain import spins,hamiltonian,norm,hs
from test_transport import embed,X,Y,Z,inner

def matrix():
    rng=np.random.default_rng(30019)
    n=6
    h=rng.uniform(-4,4,n)
    H=hamiltonian(h)[0]
    s=spins(n)
    exchange=(np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z)).real/4
    z=[embed(Z,i,n).real for i in range(n)]
    q=[h[i]*z[i]/2+(embed(exchange,i,n) if i<n-1 else 0.) for i in range(n)]
    J=[(1j*(q[i]@z[i+1]-z[i+1]@q[i]),1j*(q[i]@q[i+1]-q[i+1]@q[i])) for i in range(n-1)]
    for balanced in [False,True]:
        idx=np.flatnonzero(s.sum(axis=1)==0) if balanced else np.arange(len(s))
        E,U=eigh(H[np.ix_(idx,idx)])
        def use(B):
            return U.T@B[np.ix_(idx,idx)]@U
        def off(B):
            return B-np.diag(np.diag(B))
        w=E[:,None]-E[None,:]
        for i in [0,2,4]:
            g=[use(sum(p[i+1:])) for p in (z,q)]
            J0,J1=map(use,J[i])
            assert norm(1j*w*g[0]-J0)<1.e-10 and norm(1j*w*g[1]-J1)<1.e-10
            K=[]
            for T in [.3,1.2,10.,1.e4,np.inf]:
                def A(Q):
                    if T==np.inf: return off(Q)
                    return (1.-1./(1.-1j*T*w))*Q
                D=np.array([[inner(A(V),A(W)).real for W in g] for V in g])
                assert np.linalg.eigvalsh(D).min()>=-1.e-12
                if K: assert np.linalg.eigvalsh(D-K[-1]).min()>=-1.e-12
                K.append(D)
                for v in rng.normal(size=(3,2)):
                    F=v[0]*g[0]+v[1]*g[1]
                    assert abs(v@D@v-hs(A(F))**2)<1.e-12
                    assert abs(v@K[-1]@v-(hs(F)**2-np.sum(abs(F)**2/(1+(T*w)**2))/len(F)
                            if T<np.inf else hs(off(F))**2))<1.e-12
                    if T==np.inf: continue
                    S=.4*T
                    B=(1.-1./(1.-1j*S*w))*F
                    assert abs(hs(A(F)-B)**2-(T-S)/(T+S)*(hs(A(F))**2-hs(B)**2))<1.e-10
                    if T==.3:
                        exact=.5*quad(lambda s:np.exp(-s)*hs((np.exp(1j*s*T*w)-1)*F)**2,
                                      0.,40.,limit=400,epsabs=1.e-10)[0]
                        assert abs(exact-v@D@v)<1.e-8
            a=off(g[0]); n0=len(idx)
            E1=eigh(H[np.ix_(idx,idx)]+.000001*sum(z[i+1:])[np.ix_(idx,idx)],eigvals_only=True)
            E2=eigh(H[np.ix_(idx,idx)]-.000001*sum(z[i+1:])[np.ix_(idx,idx)],eigvals_only=True)
            assert abs(np.mean(((E1-E2)/.000002)**2)-(hs(g[0])**2-hs(a)**2))<1.e-6
            assert hs(a+off(use(sum(z[:i+1]))))<1.e-10
            if not balanced:
                for j in range(n-1):
                    G=use(sum(z[j+1:]))
                    assert abs(hs(off(G))**2-inner(np.diag(np.diag(use(sum(z[:j+1])))),
                                                   np.diag(np.diag(G))))<1.e-10
                    if j>=i: continue
                    loss=off(G)-a
                    R=use(sum(z[j+1:i+1]))
                    assert hs(R-loss-np.diag(np.diag(R)))<1.e-10
                    assert hs(loss)<=hs(off(G))+hs(a)+1.e-12
                    assert hs(R-loss)**2<=(i-j)*sum(np.mean(np.diag(use(O))**2) for O in z[j+1:i+1])+1.e-12
    print("Gram matrices, monotonicity, Abel average, slopes, interval overlaps passed")

def probability():
    # Stationary periodic vector family to test the finite-window tail argument.
    rng=np.random.default_rng(11527)
    n=301
    for w in [.1,.4,.81]:
        a=rng.normal(size=(n,n))
        a/=np.linalg.norm(a,axis=1)[:,None]
        a*=np.where((rng.random(n)<w)[:,None],1.,8.)
        b=1.1
        tail=(np.linalg.norm(a,axis=1)>b).mean()
        for R in [3,33,100]:
            m=0
            for j in range(n):
                bad=0
                for sig in [-1,1]:
                    idx=(j+(np.arange(R) if sig==1 else -1-np.arange(R)))%n
                    bad+=(abs(a[idx,j])>.25).mean()
                m+=bad
            assert m/n<=2*tail+32*b*b/R+1.e-10
    print("two-cut tail probability passed")
    for n in range(1,10):
        for good in product([0,1],repeat=n):
            for k in range(1,n+2):
                last=-k; a=0
                for i in range(n):
                    if good[i] and i-last>=k:
                        a+=1; last=i
                assert a*k>=sum(good)
    print("disjoint greedy interval bound passed")

if __name__=='__main__':
    matrix()
    probability()
