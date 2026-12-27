"""Checks of the low-frequency expansion for the averaged propagator.
Everything in this file uses floating point on auxiliary finite problems.
"""
import numpy as np
import itertools,math
from scipy.integrate import quad
pi=np.pi

def norm(A):return np.linalg.norm(A,2)
def Im(A):return (A-A.conj().T)/(2j)

def schur_test(d):
    rng=np.random.default_rng(1365+d)
    n=8;N=28
    x=np.array([1.,.7,1.4,2.1,2.55,3.31,4.3,7.])
    y=np.linspace(1.14,2.12,N)
    X=rng.normal(size=(N,n))+1j*rng.normal(size=(N,n))
    X=np.linalg.qr(X)[0]
    phi=.27;lam=1.75;m2=1+lam*phi
    q=np.sqrt(phi*(1-phi))
    indicator=np.block([[phi*np.eye(n),q*X.conj().T],[q*X,(1-phi)*X@X.conj().T]])
    assert norm(indicator@indicator-indicator)<1.e-12
    V=indicator-phi*np.eye(N+n)
    f=np.r_[np.clip(3.-x,0,1),np.zeros(N)]
    chi=np.diag(f)
    print('binary-projection Schur test, d',d)
    for kap in (.18,.09,.045,.0225):
        t=kap**4;Gamma=kap**(d+6);z=kap**2/m2+7j*Gamma
        e=np.r_[x*kap,y]**2
        B=lam*z*V
        A=np.diag(e-m2*z)
        R=np.diag((1.-f*f)/(e-m2*z))
        U=chi@B@np.linalg.inv(np.eye(n+N)-R@B)@chi
        G=np.linalg.inv(A-B)
        g=np.linalg.inv(A-U)
        rel=abs(G[0,0]/g[0,0]-1)
        # Geometric high expansion including m=6, with exact low-low zeros.
        s=chi@B
        P=0*B
        for m in range(1,7):
            P+=s@chi
            s=s@R@B
        err=norm(P-U)/kap**10
        D=-Im(A-P)
        lo=np.linalg.eigvalsh(D)[0]/z.imag
        print('  kap, U/k^4, rel, trunc/k^10, min dissip/Im z',kap,norm(U)/t,rel,err,lo)
        assert rel<1.e-10 and norm(U)<10*t and err<50. and lo>.8
        assert norm(chi@B@chi)<1.e-14 and norm((R@B)@(R@B))<5*kap**2

def radial_test(d):
    # Indicator |u|<3 toy shell. The resulting integrals are elementary.
    area=2*pi**(d/2)/math.gamma(d/2)/(2*pi)**d
    m2=1.42;h=18.
    def J(A):
        u=np.sqrt(A)
        if d==2:return .5*area*(np.log(9-A)-np.log(-A))
        return area*(3+.5*u*(np.log((3-u)/(3+u))+1j*pi))
    ref=J(1+1.e-14j)
    assert abs(ref.imag-pi*area/2)<1.e-12
    print('scalar fixed-point shell integral d, outgoing limit',d,ref)
    for kap in (.32,.16,.08,.04):
        delta=kap**(d+4)
        def F(s):return J(1+delta*(-ref.real+1j*m2*h+s))
        s=0j
        for it in range(24):
            s=F(s)
        err=abs(s-ref)
        rel=abs((-1/(1j*m2*h+s-ref.real))/(-1/(1j*(m2*h+ref.imag)))-1)
        lip=abs((F(s+1.e-4)-F(s-1.e-4))/(2.e-4))
        print(f'  kap={kap} err={err:.5g} contraction slope={lip:.5g} scaled propagator rel={rel:.5g}')
        assert err<10*delta and lip<.2
        # Nonnegative near-shell cutoff. Check the log and squared integral scalings.
        def integ(j):
            b=h*delta
            # r^2 = 1 + b tan v. Then r_weight=1/sqrt(1+tan²v).
            def fn(v):
                return .5*max(0.,1+b*np.tan(v))**((d-2)/2)*np.cos(v)**(j-2)
            return quad(fn,np.arctan(-1/b),np.arctan(8/b),epsabs=1.e-6,limit=300)[0]
        jk=integ(1)/abs(np.log(h*delta));j2=integ(2)
        print(f'     normalized L1={jk:.5g} squared L2={j2:.5g}')
        assert jk<4. and j2<4.
    # Test the uniform-in-translation angular estimate in the proof of the triple integral.
    rng=np.random.default_rng(981+d)
    a=rng.normal(size=(80000,d));a/=np.linalg.norm(a,axis=1)[:,None]
    b=rng.normal(size=a.shape);b/=np.linalg.norm(b,axis=1)[:,None]
    for rad in (.03,.004,.0006):
        z=a+b
        ratios=[]
        for s in [0.,.15,.5,.9,1.,1.01,1.5,1.95,2.,2.9,3.,4.]:
            y=np.abs(np.sum(z*z,axis=1)+s*(s+2*z[:,0])-1)
            ratios.append(np.mean(y<5*rad)/rad**.25)
        print('    cap width, max tested cap probability / width^(1/4)',rad,max(ratios))
        assert max(ratios)<2

def partitions(n,pair_only=False):
    # Canonical words, every vertex used at least twice.
    x=[0]*n
    cnt=[1]
    def go(i,singles):
        if n-i<singles:return
        if i==n:
            yield tuple(x)
            return
        for v,c in enumerate(cnt):
            if pair_only and c==2: continue
            x[i]=v;cnt[v]+=1;yield from go(i+1,singles-(c==1));cnt[v]-=1
        x[i]=len(cnt);cnt.append(1)
        yield from go(i+1,singles+1)
        cnt.pop()
    if n==1:return
    yield from go(1,1)

def keep(word,half):
    for i,(v,u) in enumerate(zip(word,word[1:])):
        if v==u and i+1!=half and word.count(v)==2:return False
    return True

def lift(arr,I,n):
    return arr.reshape(tuple(len(arr) if k in I else 1 for k in range(n)))

def enumeration_test():
    # Exact enumeration of a non-Gaussian, neighboring-input potential on a short torus.
    # Compare the recurrence to the sum of all surviving cumulant words in position space.
    N=4
    xi=np.array(list(itertools.product([-1.,1.],repeat=N)))
    X=xi+.4*np.roll(xi,-1,axis=1)+.65*xi*np.roll(xi,-1,axis=1)
    assert max(abs(X.mean(axis=0)))<1.e-13
    A=np.arange(N)
    Q=np.exp(2j*pi*np.outer(A,A)/N)/np.sqrt(N)
    r=1/(np.array([.15,.44,.91,1.13])-.45j)
    R=Q@np.diag(r)@Q.conj().T
    S=R*(X.T@X)/len(X)
    assert norm(S-np.diag(np.eye(N)@np.diag(S)))>1.e-3
    def walk(v,w):return (X*v)@R.T-w@(R@S).T
    u=np.zeros_like(X);v=u.astype(complex)+1/np.sqrt(N)
    MU=[1];K=[0]
    for n in range(1,9):
        m=np.ones((len(X),)+(N,)*n)
        for l in range(n):m*=X.reshape((len(X),)+(1,)*l+(N,)+(1,)*(n-1-l))
        M=m.mean(axis=0);c=M.copy()
        del m
        for l in range(1,n-1):
            for Y in itertools.combinations(range(1,n),l):
                I=(0,)+Y;J=tuple(k for k in range(1,n) if k not in I)
                c-=lift(K[l+1],I,n)*lift(MU[n-l-1],J,n)
        MU.append(M);K.append(c)
    def value(n,half):
        val=np.zeros((N,)*n)
        count=0
        for word in partitions(n):
            if not keep(word,half):continue
            p=1.
            for v in set(word):
                I=tuple(i for i,w in enumerate(word) if v==w)
                p=p*lift(K[len(I)],I,n)
            val+=p
            count+=1
        weights=np.ones((N,)*n,complex)/N
        if not half:weights*=r[0]
        for j in range(1,n):
            D=R if not half or j<half else R.conj().T if j>half else R.conj().T@R
            weights*=lift(D.T,[j-1,j],n)
        return np.sum(weights*val),count
    print('counterterm cancellation on a correlated cyclic law')
    for n in range(1,5):
        u,v=v,walk(v,u)
        ave=v.sum(axis=1).mean()/np.sqrt(N)
        power=np.mean(np.sum(abs(v)**2,axis=1))
        V1,c1=value(n,0);V2,c2=value(2*n,n)
        err1=abs(V1-ave)/(1+abs(ave));err2=abs(V2-power)/(1+power)
        print(f'  n={n} mean words={c1} norm words={c2} errors={err1:.5g} {err2:.5g}')
        assert err1<1.e-10 and err2<1.e-10

def check_graph(word,half):
    l=len(word)
    b=max(word)+1
    E=l-2*b # twice the excess
    # Collapse parallel edges.
    edges=sorted({(min(a,b),max(a,b)) for a,b in zip(word,word[1:]) if a!=b})
    deg=[sum(i in e for e in edges) for i in range(b)]
    B=sum(t>=3 for t in deg)
    nloops=sum(x==y for x,y in zip(word,word[1:]))
    assert nloops<=3*E+1
    assert len(edges)-b+1<=3*(B+E+1)
    assert sum(t!=2 for t in deg)<=2*(B+1)+4*E+4
    if b<2:return 0,B
    best=-1;S=None
    for tree in itertools.combinations(edges,b-1):
        # Connected iff the reduced incidence determinant is nonzero.
        H=np.zeros((b-1,b))
        for i,(a,c) in enumerate(tree):H[i,a]=1;H[i,c]=-1
        if abs(np.linalg.det(H[:,1:]))<.5:continue
        leaves={i for i in range(b) if np.sum(abs(H[:,i]))==1}
        if len(leaves)>best:best=len(leaves);S=leaves
    assert best>=2 and B<=12*best+6*E
    if not half and not E:
        assert any(sum((a==u)+(b==u) for a,b in zip(word,word[1:]))>=3 for u in S)
    return best,B

def graph_tests():
    print('maximum-leaf trees on all surviving words, last test pairings only')
    for L in (4,6,8,10,12):
        H=L//2
        cnt=0;maxB=0;ratio=0.
        for w in partitions(L,pair_only=(L==12)):
            if not keep(w,H):continue
            leaves,b=check_graph(w,H)
            if keep(w,0):check_graph(w,0)
            cnt+=1
            maxB=max(b,maxB);ratio=max(ratio,b/max(1.,leaves))
        print('   length, surviving, max branching, max branching/leaves',L,cnt,maxB,ratio)

if __name__=='__main__':
    for d in [2,3]:
        schur_test(d);radial_test(d)
    enumeration_test();graph_tests()
    print('All kinetic expansion checks passed.')
