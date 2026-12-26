"""Finite checks of fourth-order coefficients, shell counts and graph rank rules.
This is a numerical audit. It does not certify the arbitrary-order arguments.
"""
import numpy as np
from itertools import combinations, product
from math import pi,sqrt
from graph import close
from numpy.polynomial.hermite_e import hermegauss
rng=np.random.default_rng(906592121)
def diagrams():
    # Cyclic momenta and time as a single index group for the Wick test.
    N=5
    a=np.arange(N)
    J=(a[:,None]-a[None,:])%N
    for _ in range(5):
        v=rng.uniform(.02,1,N); v=(v+v[-a])/2
        c=rng.normal(size=N)
        G=rng.normal(size=N)
        C=np.diag(c*G)
        d=c+v[J]@G
        L=sum(v[q]*v[k]*G[p]*G[(p+q)%N]*G[(p+k)%N]*G[(p+k+q)%N] for q,k,p in product(a,repeat=3))
        expect=-np.dot(G*d,G*d)-L/2
        nodes,weights=hermegauss(3)
        total=0.
        for choice in product(range(len(nodes)),repeat=N):
            f=np.fft.fft(nodes[np.array(choice)])/sqrt(N)*np.sqrt(v)
            X=1j*G[:,None]*f[J]
            obs=-np.trace(C@C)+2*np.trace(C@X@X)-.5*np.trace(X@X@X@X)
            total+=obs*np.prod(weights[np.array(choice)]/sqrt(2*pi))
        close(total,expect)
    print("fourth-order planar cancellation and crossed coefficient passed")
def words(i=0,pairs=3,opened=()):
    if not pairs and not opened:
        yield ()
    if pairs:
        for rest in words(i+1,pairs-1,opened+(i,)):
            yield (i,)+rest
    for v in opened:
        for rest in words(i,pairs,tuple(u for u in opened if v!=u)):
            yield (v,)+rest
def comps(n,edges):
    x=list(range(n))
    for a,b in edges:
        i,j=x[a],x[b]
        x=[j if p==i else p for p in x]
    return len(set(x))
def bridge_free(w):
    for i in range(2*len(set(w))):
        for j in range(i+2,len(w)+1,2):
            if j-i<len(w) and 2*len(set(w[i:j]))==j-i:
                return False
    return True
def lattice_stats():
    stats=np.zeros(4,int)
    for m in range(2,6):
        for w in words(pairs=m):
            if not bridge_free(w):continue
            E=list(zip(w,w[1:]+w[:1]))
            stats[0]+=1
            # (spatial) flow matrix, entries on the successive edges
            Q=np.zeros((2*m,m+1),int)
            Q[:,0]=1
            used=set()
            for i,a in enumerate(w):
                if a in used: used.remove(a)
                else: used.add(a)
                for j in used: Q[i,j+1]=1
            for k in range(2*m):
                s=rng.integers(1,len(E)+1)
                L=rng.choice(len(E),size=s,replace=False)
                H=[e for i,e in enumerate(E) if i not in L]
                r=len(L)-comps(m,H)+1
                assert np.linalg.matrix_rank(Q[L])==r
                assert 2*r-len(L)>=min(2,len(L))
                if H:
                    assert 3*(len(H)-m+comps(m,H))<=2*len(H)
                    if m>2: assert 3*(len(H)-m+comps(m,H))<2*len(H)
                stats[1]+=1
            for cut in [1,2]:
                A=E[:-cut] if cut==1 else E
                for s in range(1,len(A)+1):
                    L=rng.choice(len(A),size=s,replace=False)
                    K=[e for i,e in enumerate(A) if i not in L]
                    dim=len(L)-comps(m,K)+1
                    assert 2*dim-s>=(1 if cut==1 else min(2,s))
                    if cut==1:
                        assert np.linalg.matrix_rank(Q[L,1:])==dim
                        stats[2]+=1
                    else: stats[3]+=1
    print("primitive cyclic words, edge sets, open and closed rank tests",stats.tolist())
def bridge_test():
    tests=0
    for k in (4,6):
        for _ in range(300):
            c=rng.permutation(k)
            w=[list(range(k)),list(c)]
            n=k
            for i in range(4):
                t=rng.integers(2)
                j,l=rng.choice(len(w[t]),2,replace=False)
                w[t].insert(max(j,l),n)
                w[t].insert(min(j,l),n)
                n+=1
            E=[list(zip(x,x[1:]+x[:1])) for x in w]
            joined=E[0]+E[1]
            if any(comps(n,[e for r,e in enumerate(joined) if r not in (i,j)])>1 for i,j in combinations(range(len(joined)),2)):continue
            for j in range(50):
                L=set(rng.choice(2*n,rng.integers(0,2*n+1),replace=False))
                H=[e for i,e in enumerate(joined) if i not in L]
                c=comps(n,H)
                if L:
                    assert len(L)-2*c+2>=min(2,len(L))
                    nr=int(all(i not in L for i in range(len(E[0]))))+int(all(i not in L for i in range(len(E[0]),len(joined))))
                    assert 3*(len(H)-n+c)-2*len(H)+2*nr<=0
                tests+=1
    print("two-loop high and low rank checks",tests)
def freq():
    for n in [8,16]:
        dt=.1
        beta=n*dt
        t=(2*np.arange(n)+1)*pi/beta
        P=np.exp(1j*t*dt)
        for _ in range(25):
            e,e1=rng.uniform(-1,3,2)
            A,B=1-dt*e,1-dt*e1
            G=dt/(P-A)
            G1=dt/(P-B)
            for j in range(n):
                l=np.exp(1j*2*pi*j/n)
                val=-dt*(A**n/(1+A**n)-B**n/(1+B**n))/(A*(l*A-B))+dt*B**n/(1+B**n)/(A*B)
                close(val,G@np.roll(G1,-j)/beta)
    print("all time-frequency contractions passed")
def scales():
    # Tests of T15 shell estimates and of T5.1 dyadic sums
    for i in range(200):
        r,g=10**rng.uniform(-12,-1),10**rng.uniform(-20,-4)
        H=sqrt(g)
        D=max(H,r)
        w=2.**np.arange(-110,30)
        a=np.sum(np.where(w<r,np.sqrt(w/r),np.where(w<=D,1.,np.sqrt(D/w))))
        assert a<12*(1+max(0,np.log(H/r)))
        amt=g*g*w/(g+w*w)
        h=r*H
        frac=np.sum(amt*np.sqrt(h/w))
        assert frac<12*g**1.5*sqrt(h/H)
        h=H/r
        width=np.maximum(w,H)
        estimate=np.where(width<=.1*h,width/h+(width/h)**2*(1+np.maximum(0,np.log(h/w))),1+np.maximum(0,np.log(width/w)))
        assert np.dot(amt,estimate)<100*g**1.5*sqrt(H/h)
    print("screened-shell bounds passed")
if __name__=='__main__':
    diagrams();freq();scales();lattice_stats();bridge_test()

