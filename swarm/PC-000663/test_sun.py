"""Finite-patch test with an exactly degenerate seed.

Small physical example using near-product eigenlabels of the arm. Then a
model with two arms, moving inner spectra and a doublet with nontrivial slope.
The geometry and scales in the asymptotic theorem are tested separately.
"""
import numpy as np
from scipy.linalg import eigh,expm
from math import log,sqrt
from test_patch import eye,X,Y,Z,pe,inner
from test_transport import embed
from test_chain import spins,norm,hamiltonian

def op_diag(A): return np.diag(np.diag(A))
def shell_gap(e,label):
    mask=label[:,None]!=label[None,:]
    if not np.any(mask): return np.inf
    return np.min(np.abs(e[:,None]-e[None,:])[mask])

def prefix():
    # The leftmost spin of the two-spin seed is an exact spectator.
    b=2
    h=np.array([11.,-40.,132.,492.,-1550.])
    m=len(h); n=b+m; na=2**m
    d=2**n
    I=np.eye(d)
    V=embed((np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z))/4,b-1,n).real
    def arm(l):
        H=hamiltonian(h[:l])[0]
        e,u=eigh(H); ids=np.argmax(abs(u),axis=1)
        u=u[:,ids]*np.sign(np.diag(u[:,ids]))
        assert np.min(np.diag(u))>.98
        return embed(u,b,n)
    U=arm(m)
    HA=embed(hamiltonian(h)[0],b,n)
    D=U.T@HA@U
    assert norm(D-op_diag(D))<1.e-9
    D=op_diag(D)
    Vp=[]
    for p in range(1,m+1):
        T=arm(p)
        Vp.append(T.T@V@T)
        assert norm(Vp[-1]-pe(Vp[-1],range(b+p)))<1.e-11
    # Keep the full, fixed D. First bond spin is part of the seed.
    # keys[P] holds which opened labels a sorted inner eigenvalue has.
    E=[]
    for t in range(2**(m-1)):
        ids=np.arange(t,d,2**(m-1))
        E.append(np.linalg.eigvalsh((D+Vp[0])[np.ix_(ids,ids)]))
    E=np.array(E); key=np.zeros_like(E,dtype=int)
    assert np.min(abs(np.diff(E,axis=1)))<1.e-12
    opened=1
    accumulated=0.
    previous=[np.diag(spins(n)[:,j]) for j in range(b+1,n)]
    gaps=[]; changes=[]
    while opened<m:
        q=opened+1; ng=2**(m-q)
        diff=norm(Vp[q-1]-Vp[opened-1])
        updated=[np.zeros_like(D) for a in previous]
        out=[]; labels=[]; g0=np.inf; g1=np.inf
        for t in range(ng):
            a=np.r_[E[t],E[t+ng]]
            new=np.r_[np.zeros(E.shape[1],dtype=int),np.ones(E.shape[1],dtype=int)]
            tags=np.r_[key[t],key[t+ng]]*2+new
            order=np.argsort(a); a=a[order]; tags=tags[order]
            ids=np.arange(t,d,ng)
            block=(D+Vp[q-1])[np.ix_(ids,ids)]
            e,w=eigh(block)
            g0=min(g0,shell_gap(a,new[order]))
            g=shell_gap(a,tags)
            assert diff<g/4
            assert np.max(abs(e-a))<diff+1.e-10
            g1=min(g1,shell_gap(e,tags))
            for k,P in enumerate(previous):
                if k+2<=q: y=1-2*((tags>>(q-k-2))%2)
                else: y=spins(n)[ids,b+1+k]
                A=P[np.ix_(ids,ids)]
                R=(w*y)@w.T
                assert norm(R-A)<=4*sqrt(len(ids))*diff/g+1.e-9
                updated[k][np.ix_(ids,ids)]=R
            out.append(e); labels.append(tags)
        g_lower=min([g0]+gaps)
        assert g1>=g_lower-2*diff-1.e-9
        gaps.append(g1)
        tr=max(norm(x-y) for x,y in zip(updated,previous))
        changes.append(tr)
        accumulated+=4*sqrt(2**(b+q))*diff/g_lower
        print("opened",q,"V increment %.6g shell gap %.6g residual gap %.6g drifts %.6g"%
               (diff,g0,g1,tr))
        E=np.array(out); key=np.array(labels); previous=updated; opened=q
    H=HA+V; z=[np.diag(s) for s in spins(n).T]
    Q=[U@op_diag(U.T@p@U)@U.T for p in z]
    total=sum(z)
    assert norm(sum(Q)-total)<1.e-10
    center=total.copy()
    for j in range(b+1,n):
        P=U@previous[j-b-1]@U.T
        assert norm(P-U@z[j]@U.T)<accumulated
        assert norm(H@P-P@H)<1.e-8
        assert norm(P@P-I)<1.e-11
        assert inner(P,z[j])>.96
        center=center-P
    # This use of exact labels omits the small pinch error in the theorem.
    assert norm(H@center-center@H)<1.e-8
    e,w=eigh(H)
    for j in range(b+1):
        Aj=w.T@z[j]@w
        me=np.abs(e[:,None]-e[None,:])<1.e-8
        mass=np.sum(abs(Aj[me])**2)/d
        target=abs(inner(center,z[j]))**2/inner(center,center)
        assert mass+1.e-11>=target>0.
    print("magnetic sum, permanent memory and exact degeneracies passed, last drift %.6g"%changes[-1])

def inner_levels():
    rng=np.random.default_rng(10031)
    B=rng.normal(size=(8,8))
    R=(B+B.T)/9.
    # Include a spectator and two inner registers with small noncommuting changes.
    J=embed(Z.real,1,3); G=embed(X.real,2,3)
    def evol(t):
        # a doublet on one arm with a nonvanishing gap derivative on this segment
        lam=np.sqrt((t+.08)**2+.07**2)
        f=t**2*1.e-3
        e1=np.linalg.eigvalsh(R+J*f)+lam+f
        e2=np.linalg.eigvalsh(R+G*f)-lam+2.7
        return e1[:,None]-e2[None,:]
    le=np.array([.2,.21,.3,.305,.45,.6])
    diff=np.diff([evol(x) for x in le],axis=0)/np.diff(le)[:,None,None]
    assert np.min(diff)>1.9
    vals=np.array([evol(x) for x in np.linspace(.2,.6,3001)])
    for small in [.0005,.001,.002,.005]:
        assert np.max((abs(vals)<small).sum(axis=0))<=1.+(2*small/1.9)/(.4/3000)
    print("two inner registers, doublet secant minimum %.8g"%np.min(diff))

def cut_rotations():
    rng=np.random.default_rng(991)
    n=6
    # Ordered rotations on two sides with exponential range weights.
    R=S=embed(X.real,0,n)
    p=4
    cumulative=0.
    for k in range(5):
        G=np.zeros_like(S); K=np.zeros_like(S)
        for i in range(n):
            for j in range(i,n):
                x=rng.normal(size=(2**(j-i+1),)*2)
                a=embed((x-x.T)/norm(x)*.15**(j-i+1),i,n)
                G+=a
                if j<p: K+=a
        # Duhamel error from terms across the cut. Use sampled integrals.
        T=G-K; y=[]
        for t in np.linspace(0.,1.,101):
            A=expm(K*t)
            r=A@S@A.T
            y.append(norm(T@r-r@T))
        cumulative+=max(y)
        x=expm(G); z=expm(K)
        R=x@R@x.T; S=z@S@z.T
        assert norm(R-S)<=cumulative+1.e-12
    print("prefix rotation residual %.6g sum of commutator maxima %.6g"%(norm(R-S),cumulative))

def powers():
    s=1.e-10
    for t in [1.e12,1.e15]:
        u=t/(16*100)
        for r in [int(t**.25*200),int(t**.5)]:
            b=int(t*r*1.e-10)
            assert b*log(2)<u*r/10**6
            for d in (r,2*r,4*r):
                assert d>2*t**.05
                assert (2*b+32*d)*log(2)+3*t*s*2*d-u*d/100<-u*d/200
                assert (b+5*d)*log(2)/2-u*d/5+u*d/100<-u*d/8
                assert t*s*(8*d+1)/6+(4*d+1)*log(2)<u*d/10000
    print("shell, seed entropy and radius inequalities passed")

if __name__=='__main__':
    prefix()
    inner_levels()
    cut_rotations()
    powers()

