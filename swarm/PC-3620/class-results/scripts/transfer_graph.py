"""Support of the Schur paths, a weighted Fourier graph and model slabs."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,inv,solve
from scipy.sparse.csgraph import shortest_path
rng=np.random.default_rng(19891)
def complement():
    high=den=0.
    for j in range(900):
        p=rng.normal(size=3)
        p=p/norm(p)*(10**rng.uniform(-1,3))
        b=.02
        if abs(p@p-1)<b:continue
        z=.01*b*rng.random()*np.exp(2j*np.pi*rng.random())
        u=p+z*np.array([0.,0.,1.])
        A=(u@u-1)*np.eye(3)-np.outer(u,u)
        L=(np.eye(3)-np.outer(u,u))/(u@u-1)
        den=max(den,norm(A@L-np.eye(3)))
        high=max(high,norm(L,2)*b)
    assert den<1.e-8 and high<10.
    print('complex free electric inverse error %.5g scaled norm %.4g'%(den,high))
def paths():
    n=43
    # Chain of label lifts with some direct shortcuts
    u=np.arange(n)
    r=abs(u[:,None]-u)
    V=((r==1)+.6*(r==4))*.29
    L=(u%3==0)
    L[0]=True
    M=~L
    delta=.006
    b=.23
    E=rng.choice([-1.,1.],sum(M))*rng.uniform(b,1.,sum(M))
    C=np.diag(E)-delta*V[M][:,M]
    B=V[L][:,M]
    A=np.diag(rng.uniform(-.1,.1,sum(L)))-delta*V[L][:,L]
    H=A-delta**2*B@solve(C,B.T)
    exact=np.block([[A,-delta*B],[-delta*B.T,C]])
    y=rng.normal(size=sum(L))
    y0=np.r_[y,delta*solve(C,B.T@y)]
    assert norm(exact@y0-np.r_[H@y,np.zeros(sum(M))])<1.e-13
    P=A.copy()
    T=B/E[None,:]
    near=shortest_path((V!=0).astype(float),directed=False)[L][:,L]
    D=np.zeros_like(near)
    D[near==1]=1.
    D[(near>1)&(near<10)]=(b/delta)**(near[(near>1)&(near<10)]-1)
    dist=shortest_path(np.ascontiguousarray(D),directed=False)
    val=np.minimum(1,dist[0]/dist[0,-1])
    assert abs(val[0])<1.e-14 and val[-1]==1
    lim=0.
    for j in range(1,8):
        if j==1:term=-delta*V[L][:,L]
        else:
            term=-delta**j*T@B.T
            T=T@V[M][:,M]/E[None,:]
            P+=term
        assert max(abs(term[near>j]),default=0.)==0.
        span=max(abs(val[:,None]-val[None,:])[near<=j])
        assert span<=min(1,(b/delta)**(j-1)/dist[0,-1])+1.e-11
        assert norm(term,2)<=delta*(delta/b)**(j-1)
        lim+=4*span*delta*(delta/b)**(j-1)
        assert norm(P-H,2)<2*delta*(delta/b)**j
    actual=norm((val[:,None]-val[None,:])*H,2)
    assert actual<lim+1.e-11
    print('distance %.5g Schur tail %.4g commutator %.5g majorant %.5g'%(dist[0,-1],norm(H-P,2),actual,lim))
def geometry():
    for r in (.01,.06,.1):
        b=.1*r*r
        n=90000
        x=rng.normal(size=(n,3))
        x[:,2]=abs(x[:,2])
        x/=norm(x,axis=1)[:,None]
        x*=np.sqrt(1+rng.uniform(-b,b,n))[:,None]
        x=x[x[:,2]>1-r*r]
        x=np.vstack([x,[0,0,1.]])
        e=np.array([0,0,1.])
        assert max(norm(x-e,axis=1))<=2*r
        p=rng.normal(size=(len(x),3))
        p/=norm(p,axis=1)[:,None]
        p*=np.sqrt(1+rng.uniform(-b,b,len(x)))[:,None]
        q=x-p
        g=abs(norm(q,axis=1)**2-2*q@e)
        assert max(g-4*r*norm(q,axis=1))<=2*b
        print('cap r %.3g points %d max distance/r %.4g'%(r,len(x),max(norm(x-e,axis=1))/r))
    for _ in range(1000):
        q=rng.normal(size=(3,3))
        K=23
        j=rng.integers(-K,K+1,(2,3))
        a=np.cross(j[0],j[1])
        if norm(a)==0:continue
        D=np.cross(*(j@q))
        D/=norm(D)
        h=(q@D)@a/(a@a)
        assert max(abs(q@D-h*a))<1.e-10
        assert max(abs(a))<=2*K*K
    print('integer normal relation check passed')
if __name__=='__main__':
    complement()
    paths()
    geometry()

def three():
    # Explicit exponents and the two geometries of the short-word subspace
    for m in [1,2,5,40,1000]:
        t=1./(100*(2*m+1)**3)
        for Q in np.geomspace(1.e-8,1.,10):
            a=Q/(100*m*m)
            b=min(t*a,a*a)/100
            assert b>=Q*Q/(1.e9*m**5)
            D=1.e-24*Q*Q/m**7
            assert D<=1.e-12*b and 2*m**3*D<=a*a/100
            assert 6*m*m*a<Q
            assert .81*a*a-.02*a*a>b
            assert .5-a-3*b>1./3
            assert (t-6*b)*a>2*b
    for _ in range(120):
        P=rng.normal(size=(3,3))
        G=rng.integers(-3,4,(3,3))
        if abs(np.linalg.det(G))<.1: continue
        a=norm(G@P,axis=1).max()
        assert norm(P,axis=1).max()<=54*a
    for m in [3,10,30]:
        r=1./(500*m)
        b=r*r/10
        assert 4*r*m<.1
        assert 2*b+4*r*3<.1
    # Period discrepancy by elementary thin-shell volume
    ratio=0.
    for d in np.geomspace(1.e-8,.5,80):
        val=4*np.pi/3*((1+d)**1.5-(1-d)**1.5)
        ratio=max(ratio,val/d)
        assert val<20*d
    print('three-mode estimates, determinant check, max shell ratio %.6g'%ratio)
def derivative():
    z,w=np.polynomial.legendre.leggauss(80)
    d=-16*z*(1-z*z)**3
    d2=-32*(1-z*z)**2*(1-7*z*z)
    const=np.sqrt(np.dot(w,d*d+d2*d2)*.25)
    print('cutoff derivative constant %.6g'%const)
    assert const<100.
    best=0.
    for k in range(60):
        n=23
        # finite factors interspersed with arbitrary diagonal contractions
        p=rng.uniform(-1,1,n)
        f=np.maximum(0.,1-4*(p-1)**2)**4
        W=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        W=(W+W.conj().T)
        W=W/norm(W,2)
        V=(p[:,None]-p)*W
        K=norm(V,2)
        T=W
        for j in range(1,6):
            U=(p[:,None]-p)*T
            a=norm(U,2)
            assert a<=j*K+1.e-12
            c=norm((f[:,None]-f)*T,2)
            assert c<=const*a+1.e-12
            best=max(best,c/a)
            T=(T*rng.uniform(-1,1,n))@W
    print('largest sampled multiplier norm ratio %.6g'%best)
if __name__=='__main__':
    three()
    derivative()
    print('PASS')
