"""Finite-window tracial commutator approximations, independent variable checks."""
from itertools import product, combinations
from numpy import pi
import numpy as np
from scipy.linalg import eigh, norm
from scipy.integrate import quad
from test_chain import hamiltonian, spins, exchange
from test_matching import matching, leading

def labeled(x,W):
    n=len(x); N=2**n
    S=spins(n); H=hamiltonian(W*x)[0]
    U=np.zeros_like(H); E=np.zeros(N)
    for m in range(-n,n+1,2):
        q=np.where(S.sum(axis=1)==m)[0]
        e,u=eigh(H[np.ix_(q,q)])
        ix=np.argmax(abs(u),axis=0)
        assert np.min(np.max(abs(u),axis=0))>.96 and len(set(ix))==len(ix)
        U[np.ix_(q,q[ix])]=u*np.sign(u[ix,np.arange(len(ix))])
        E[q[ix]]=e
    return E,U

def partial(i,n,K):
    V=2*exchange(n,i)
    assert np.max(abs(V@V-np.diag((spins(n)[:,i]!=spins(n)[:,i+1]).astype(float))))<1.e-13
    return V

def exact(E,A,B,T):
    # Matrix element expansion of the squared commutator. Use centered
    # frequency differences and isolate the zero and (E_u-E_v) terms.
    E=E.astype(np.longdouble)
    r=0
    for i in range(len(A)):
        for j in range(len(A)):
            x=A[i]*B[:,j]; y=-B[i]*A[:,j]
            f=np.r_[E[i]-E,E-E[j]]
            f[len(E)+i]=f[j]
            f[len(E)+j]=f[i]
            c=np.r_[x,y]
            for a,b in [(j,len(E)+i),(i,len(E)+j)]:
                c[a]+=c[b]; c[b]=0.
            use=np.nonzero(c)[0]
            w=f[use]
            if not len(w): continue
            r+=c[use]@np.sinc((T*(w[:,None]-w[None,:])/pi).astype(float))@c[use]
    return r/len(A)

def flip(E,n,a,b,T):
    l=3<<(n-2-a); r=3<<(n-2-b)
    s=spins(n)
    active=np.where((s[:,a]!=s[:,a+1]) & (s[:,b]!=s[:,b+1]))[0]
    E=E.astype(np.longdouble)
    g=E[active]+E[active^l^r]-E[active^l]-E[active^r]
    return 2*np.sum(1-np.sinc(T*g/pi))/len(E)

def tests():
    n=6; left=1; right=4
    x=np.array([.85,-.44,.639,-.816,.352,-.171])
    S=spins(n); V=[partial(i,n,S) for i in range(n-1)]
    for W in [32.,128.,512.]:
        E,U=labeled(x,W)
        R=[U.T@v@U for v in V]
        zz=[]
        for i in [left,right]:
            A=U.T@np.diag(S[:,i])@U
            Q=np.diag(S[:,i]).astype(float)
            for k in [i-1,i+1]:
                Q-=V[min(i,k)]/((x[i]-x[k])*W)
            assert np.max(abs(Q-A))<25/W**2
            zz.append(A)
        decomp=0.; paired=0.; errmax=0.; zerr=0.
        for T in [W,W**3,W**5]:
            decomp=0.; factor=0.
            for a,b in product([0,1],[3,4]):
                f=flip(E,n,a,b,T)
                assert abs(f-exact(E,V[a],V[b],T))<1.e-6
                w=1/((x[a]-x[a+1])*(x[b]-x[b+1]))**2
                decomp+=w*f
                factor+=w
                if a==0 and b==4:
                    err=abs(f-exact(E,R[a],R[b],T))
                    assert err<40/W
                    errmax=max(errmax,err)
            measured=exact(E,*zz,T)
            e=abs(W**4*measured-decomp)/factor
            assert e<40/W
            zerr=max(zerr,e)
        print("W %.0f, max swap / rescaled Z errors %.7g %.7g"%(W,errmax,zerr))
    # Leading scale for different connecting patterns.
    x=np.array([1,8,2,16,4,32.])
    n=len(x)
    p=1
    for W in [4.,8.,16.]:
        E,_=labeled(x,W)
        relative=[]
        for s in product([-1,1],repeat=n-4):
            def ix(t): return sum(2**j*(i==-1) for j,i in enumerate(t[::-1]))
            m=sum(a*b*E[ix((-a,a,*s,b,-b))] for a,b in product([1,-1],repeat=2))
            est=float(leading(list(map(int,x[1:-1])),s))/W**(2*(n-3)-2-matching(s))
            relative.append(abs(m/est-1))
        # This specific choice stays away from roundoff.
        print("W %.0f, maximum finite difference relative error %.6g"%(W,max(relative)))
        assert max(relative)<p
        p=max(relative)

def sections():
    for t in [.001,.1,.25,.5]:
        for z in [-1.,-.9,0.,.19,1.1,.3+.1j]:
            m=quad(lambda x: max(1.,abs(x-z)**(-t))/2.,-1,1,
                   points=[u for u in [np.real(z),np.real(z)+1,np.real(z)-1] if -1<u<1],
                   limit=200)[0]
            assert m<=1+2*t+1.e-7
    rng=np.random.default_rng(125)
    for n in range(1,18):
        # Probability of short matching counts by independent disjoint bonds.
        pr=sum(matching(s)<n/20 for s in product([1,-1],repeat=n))/2**n
        assert pr<=3*np.exp(-.04*n)
    # Enumerate all possible placements of simple bridges and verify excess
    # length and degree accounting at the lowest orders, including one extra.
    for d in range(2,10):
        for _ in range(20):
            s=list(rng.choice([-1,1],d-1)); K=matching(s)
            for r in range(K+2):
                for br in combinations(range(d),r):
                    B=[-1,*br,d]
                    I=[(i+1,j) for i,j in zip(B,B[1:])]
                    k=[matching(s[max(0,i-1):j]) for i,j in I]
                    if any(v==0 for v in k[1:-1]): continue
                    assert sum(k)<=K
                    j=K+1-r
                    assert sum(max(0,v-1) for v in k)<=j
                    assert 2*sum(b-a for a,b in I)+r==2*d-K-1+j
    print("root sections, short matching tails and bridge budgets passed")

if __name__=='__main__':
    sections()
    tests()
