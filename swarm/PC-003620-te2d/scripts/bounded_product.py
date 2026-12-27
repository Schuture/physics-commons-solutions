"""Small numerical tests of the product, block graph, and matrix moment arguments.
Does not prove the bounds."""
import numpy as np
from numpy.linalg import norm,svd
from itertools import product,combinations
from math import factorial,pi,log,ceil
rng=np.random.default_rng(81231)
def allsigns(n):return np.array(list(product([-1.,1.],repeat=n)))
def trace_power(A,p):
    return np.sum(svd(A,compute_uv=False)**(2*p))
def moments():
    # Exhaust all signs in examples of rectangular Khintchine and a separated sum.
    for n,r,d in [(3,4,2),(2,4,5),(5,2,1)]:
        a=rng.normal(size=(n,r,d))+1j*rng.normal(size=(n,r,d))
        for p in [1,2,3,4]:
            lhs=np.mean([trace_power(np.tensordot(v,a,axes=1),p) for v in allsigns(n)])
            rhs=(2*p-1)**p*(trace_power(np.hstack(a),p)+trace_power(np.vstack(a),p))/2
            assert lhs<=rhs*(1+1.e-8)
    a=rng.normal(size=(2,3,2,2,3))
    for p in [1,2,3]:
        lhs=np.mean([trace_power(np.einsum('ijkuv,i,j,k->uv',a,x,y,z),p)
             for x in allsigns(2) for y in allsigns(3) for z in allsigns(2)])
        rhs=0.
        for s in product([0,1],repeat=3):
            j=[i for i in range(3) if s[i]]+[3];k=[i for i in range(3) if not s[i]]+[4]
            b=np.transpose(a,j+k).reshape(np.prod([a.shape[t] for t in j]),-1)
            rhs+=trace_power(b,p)
        assert lhs<=(2*p)**(3*p)*rhs
    print('All-sign rectangular and three-factor trace tests passed.')
def grouping(N,B):
    edges={}
    omitted=0
    for l in range(B,2*B):
        if l%2:
            for j in range(N):
                k=j+l
                if k>=(N//B)*B:
                    omitted+=1
                    continue
                u,v=j//B,k//B
                assert v-u in (1,2)
                edges.setdefault((u,v),[]).append((j,l))
    assert omitted<=3*B*B
    buckets=[[] for _ in range(4)]
    for (u,v),e in edges.items():
        d=v-u
        buckets[2*(d-1)+(u//d)%2].append(e)
        assert len(e)<=B*B
    for a in buckets:
        blocks=[v for edge in a for j,l in [edge[0]] for v in (j//B,(j+l)//B)]
        assert len(set(blocks))==len(blocks)
    return [a for a in buckets if a]
def group_test():
    peak=0
    for N in [13,33,65,69,101,129,157,513,641]:
        for p in range(9):
            B=2**p
            if N>=8*B:
                groups=grouping(N,B)
                peak=max(peak,len(groups))
    print('Dyadic graph checks passed. Most matchings in sample',peak)
def flat():
    # A small torus. Test operator factorization for all separations of 3 slots.
    L=19
    f=[[rng.normal(size=L) for _ in range(2)] for _ in range(3)]
    F=np.fft.fft(np.eye(L))/np.sqrt(L)
    a=[[F@np.diag(z)@F.conj().T for z in g] for g in f]
    w=1./np.sqrt(1+np.arange(L)**2)
    E=np.diag(w)
    def mats(sub):
        out=[]
        for j in product([0,1],repeat=len(sub)):
            m=np.eye(L)
            for i,k in zip(sub,j):
                m=m@a[i][k]
            out.append(m)
        return out
    def Nrm(sub):
        return norm(np.vstack([E@m for m in mats(sub)]),2)
    for z in product([0,1],repeat=3):
        s=[j for j in range(3) if z[j]]
        t=[j for j in range(3) if not z[j]]
        S=mats(s);T=mats(t)
        A=np.block([[E@u@v@E for v in T] for u in S])
        assert norm(A,2)<=(1+1.e-9)*Nrm(s)*Nrm(t)
        assert np.linalg.matrix_rank(A)<=L
        if s:
            for t0 in range(len(s)):
                rem=s[t0:]
                u=np.array([np.sum(np.array(f[j])**2,axis=0) for j in rem])
                b=np.max(np.prod(u,axis=0))
                assert Nrm(s)**2<=(1+1.e-9)*b*Nrm(s[:t0])**2
                assert b<=(np.max(np.sum(u,axis=0))/len(rem))**len(rem)*(1+1.e-9)
            # Test the convolution bound by sum of translated denominators.
            upper=np.zeros(L)
            for m in S:
                c=abs(m[:,0])
                upper+=sum(c)*sum(v*np.roll(w*w,-j) for j,v in enumerate(c))
            assert Nrm(s)**2<=(1+1.e-9)*max(upper)
    print('Rank, factorization, slot removal and weighted shift checks passed.')
def expansion():
    n=6
    f=rng.normal(size=(n,19))
    eps=rng.choice([-1.,1.],n)
    h=f*eps[:,None]
    S=sum(np.max(abs(b))**2 for b in f)
    alpha=.82/np.sqrt(S)
    value=np.prod(1+1j*alpha*h,axis=0).imag/alpha
    assert np.max(abs(value))<=np.exp(alpha*alpha*S/2)/alpha
    def element(m):
        return sum(np.prod(h[list(c)],axis=0) for c in combinations(range(n),m))
    assert np.allclose(value,element(1)-alpha**2*element(3)+alpha**4*element(5))
    m=3
    mixed=0.
    for part in product(range(m),repeat=n):
        mixed+=np.prod([np.sum(h[np.array(part)==j],axis=0) for j in range(m)],axis=0)
    assert np.allclose(mixed/m**n*(m**m/factorial(m)),element(m))
    print('Product identity and all 729 partition choices passed.')
def amplitude():
    # Check independent flips, pointwise squares, and means on small blocks.
    N=9
    for B in [1,2]:
        for a in grouping(N,B):
            e=allsigns(N)
            for _ in range(5):
                vals=[]
                frozen=[]
                flip=[]
                for edge in a:
                    c=[.4/B*rng.uniform(-1,1) for pair in edge]
                    H=sum(w*e[:,j]*e[:,j+l] for w,(j,l) in zip(c,edge))
                    vals.append(H**2)
                    sig=e[:,(edge[0][0]//B)*B]
                    flip.append(sig)
                    frozen.append(sig*H)
                    assert abs(np.mean(H**2)-sum(w*w for w in c))<1.e-9
                Y=np.sum(vals,axis=0)
                assert np.mean(Y)<=.08*N/B
                for t in [.01,.3,.7]:
                    assert np.log(np.mean(np.exp(t*(Y-Y.mean()))))<=len(vals)*B**4*t*t/8
                F=np.array(frozen).T
                for signs in allsigns(len(a)):
                    on=np.all(np.array(flip).T==signs,axis=1)
                    assert np.isclose(on.mean(),.5**len(a))
                    assert np.allclose(np.mean(F[on],axis=0),F.mean(axis=0))
                    assert np.allclose(np.mean(F[on]**2,axis=0),np.mean(F**2,axis=0))
    print("Pointwise means, concentration estimate and conditional signs passed.")
def constants():
    for m in range(3,1000):
        for k in [2,3]:
            u=m-k
            for a in {0,1 if u else 0,u//2,u}:
                b=u-a
                assert u*log(max(1,u)/2)<=a*log(max(1,a))+b*log(max(1,b))+1.e-9
            assert (m*log(m)-u*log(max(u,1)))/2 < log(30)+m*log(1.25)
    print('Split arithmetic and moment-summation margins passed.')
if __name__=='__main__':
    moments()
    group_test()
    flat()
    expansion()
    amplitude()
    constants()
