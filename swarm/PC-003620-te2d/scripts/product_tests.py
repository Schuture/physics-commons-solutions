"""Small-case tests of product.md, supplements the all-sign tests."""
import numpy as np
from itertools import product
from scipy.special import logsumexp, gammaln
from angular_test import data,circ
rng=np.random.default_rng(1905)
def block(n,B):
    A=.3
    h=np.pi/n
    v=np.exp(1j*h*np.arange(2*n))
    _,tp,te,_=data(n)
    t=data(n)[0]
    gt=circ(t)
    P=circ(tp)
    shifts=[]
    edges={}
    inside={}
    out=[]
    for j in range(2*n):
        for l in range(n):
            k=(j+l)%(2*n)
            coeff=P[j,(k+n)%(2*n)]
            primary=gt[j,(k+n)%(2*n)] if l%2 else 0
            u=j%n
            w=k%n
            if j<n and j+l<n and l%2 and j//B==(j+l)//B:
                inside.setdefault(j//B,[]).append((j,k,primary))
            if l and (u//B!=w//B or u+l>=n or l%2==0):
                out.append((u,w,v[j]+v[k],coeff))
            elif l:
                out.append((u,w,v[j]+v[k],coeff-primary))
            if l:
                edges.setdefault(tuple(sorted((u,w))),[]).append((j,l))
            shifts.append((u,w,v[j]+v[k],coeff))
    assert all(len(s)==4 for s in edges.values())
    p0=P[0,0]
    for X in rng.normal(size=3)+1j*rng.normal(size=3):
        def phase(q):return np.exp(1j*(q*np.conj(X)).real)
        M=np.zeros((n,n),complex)
        for u,w,q,c in out:
            M[u,w]+=c*phase(q)/2
            M[w,u]+=c*phase(q)/2
        assert np.max(abs(M.imag))<1e-12
        constant=p0+sum(c*phase(q) for u,w,q,c in shifts if u==w)
        assert abs(constant)<3
        M=M.real
        assert np.sum(M**2)<10*n*(1+np.log(B))/B
        s=np.array(list(product([-1.,1.],repeat=n)))
        raw=p0+sum(c*phase(q)*s[:,u]*s[:,w] for u,w,q,c in shifts)
        H=np.array([sum(2*phase(v[u]+v[w]).real*c*s[:,u]*s[:,w] for u,w,c in block) for block in inside.values()])
        eps=s[:,[next(u for u in range(j*B,min((j+1)*B,n)) if u%2==0) for j in inside]].T
        assert np.max(abs(raw-H.sum(axis=0)-constant-np.einsum('si,ij,sj->s',s,M,s)))<1e-12
        d=np.sum(H**2,axis=0)
        assert d.mean()<=.18*n+1e-12
        for j in range(len(H)):
            assert np.max(abs(H[j]))<=B*(1+np.log(B))
        t=.2
        val=np.linalg.eigvalsh(M)
        assert 2*t*max(abs(val))<1
        ln=logsumexp(t*np.einsum('si,ij,sj->s',s,M,s))-np.log(len(s))
        gauss=-.5*np.sum(np.log(1-2*t*val))
        assert ln<=gauss+1e-10 and gauss<=t*t*np.sum(val**2)/(1-2*t*max(abs(val)))+1e-10
        for signs in product([-1.,1.],repeat=len(H)):
            chosen=np.all(eps.T==signs,axis=1)
            assert np.mean(chosen)==1/2**len(H)
            # Check conditional law of the whole F vector via sorted columns rounded.
            def canon(A):
                return sorted(tuple(x.round(10)) for x in A.T)
            assert canon((eps*H)[:,chosen])==canon((eps*H)[:,np.all(eps.T==1,axis=1)])
    print('N',n,'B',B,'real signs tested',len(s),'passed')
def ranges():
    # exponents are converted to logs using natural base.
    for L in (1e8,1e9,1e12,1e18):
        T=1e-6
        assert np.log(2000)+4*np.log(L)<.01*L
        assert 10*(1+np.log(2*L*L))<np.sqrt(L)
        assert 2600*np.sqrt(L)<L
        assert np.log(1e15)-.06*L<0 # grid triangle
        assert np.log(1e20)-.005*L<-.001*L
        U=12*T*np.sqrt(L)
        full=4+6*np.log(L)+.5*np.log(2)+np.log(U**2+U**3)-np.log(T)-.0005*L+2*U**2
        assert full<-.00025*L
        print('log N',L,'log bound over products',round(full,2))
    for U in (.001,.05,.3,1.,2.,10.,30.):
        k=np.arange(1,30001)
        vals=k*np.log(U)+.5*k*np.log(2/k)
        assert logsumexp(np.r_[0,vals])<=.5*np.log(2)+2*U**2
        assert np.all(gammaln(k+1)<=k*np.log(k)+1e-9)
def sublevels():
    maxbad=0.
    for a in [.0001,.03,.1,.5,.979,1,1.0001,3,4.99,6]:
        phi=np.linspace(0,2*np.pi,200003,endpoint=False)
        Y=np.cos(phi)**2
        P=-256*Y**2+32*(a*a+1)*Y-(1-a*a)**2
        Q=-3072*Y**3+832*(a*a-1)*Y**2+(-48*a**4-32*a*a+80)*Y+(a*a-1)**3
        for d,V in [(2,P),(3,Q)]:
            for t in np.geomspace(1e-15,.1,12):
                mass=np.mean(abs(V)<t)
                maxbad=max(maxbad,mass/(t**(1/(2*d))+1/len(phi)))
                assert mass<=100*(t**(1/(2*d))+1/len(phi))
    print('worst sublevel fraction relative to bound without factor 100',maxbad)
if __name__=='__main__':
    for n,B in [(9,2),(9,3),(13,4)]:block(n,B)
    ranges()
    sublevels()
