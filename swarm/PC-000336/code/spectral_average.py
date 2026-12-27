"""Small checks on site averaging, counting and normalized level velocities.
The finite Hermitian tests use an artificial gapped system to expose matrix
identities and compare two independent integrations. Physical data are under sim/.
"""
import numpy as np
from numpy.linalg import norm,eigvalsh,eigh,inv
from scipy.linalg import eigvalsh as geneig
from math import sqrt,pi
from itertools import product
rng=np.random.default_rng(1241312)
s=.75
def cm(*n):return rng.normal(size=n)+1j*rng.normal(size=n)
def herm(n):return (lambda a:(a+a.T.conj())/2)(cm(n,n))
def twosite():
    # Diagonal resolvent factor at common shift r and difference b.
    n=5
    t=herm(2*n)+1.7*np.eye(2*n)
    u,v=cm(2,2*n)
    u/=norm(u);v/=norm(v)
    a=rng.uniform(size=(10000,2))
    z=1/a
    d=np.abs(z[:,0]-z[:,1])
    r=z.min(1)
    assert (np.prod(a,1)**2<=r**(-2)*(1+d)**(-2)).all()
    h=np.eye(2*n)*z[:,None,:].repeat(n,axis=-1)
    W=inv(h-t)
    sample=np.mean(abs(u.conj()@W@v)**s)
    assert sample<8/(1-s)
    err=0
    for _ in range(100):
        L=herm(n)
        R=herm(n)
        # Nonpositive tail costs no positive index, positive contribution has rank one.
        p=cm(n)
        A=2*np.outer(p,p.conj())
        a=-L@L+(1/8)*np.eye(n)+A
        x,D=eigh(R)
        total=sum(abs(x)**s)
        rank=(eigvalsh(a+R)>=1).sum()
        assert rank<=2*np.trace(A).real+3*total
        err=max(err,norm((D*x)@D.T.conj()-R))
    print('two-site moment at s=.75, SVD expansion error',sample,err)
def schur():
    sites,n=5,3
    # A finite weighted pencil with a zero kernel. The random blocks are only electric.
    N=sites*n
    U=np.eye(N)
    C=(lambda q,d:(q*d)@q.conj().T)(np.linalg.qr(cm(N,N))[0],np.r_[np.zeros(4),np.linspace(.3,.5,5),np.linspace(.66,.86,6)])
    L=C@C
    f=.61
    W=1+np.zeros(N)
    K=f**2*inv(L-f*f*np.diag(W))
    h=herm(N)*.001
    D=W.copy()
    u=np.repeat(rng.uniform(0,1,size=sites-1),n)
    D[n:]+=u
    B=inv(np.diag(1/u)-K[n:,n:])
    M=K[:n,:n]+K[:n,n:]@B@K[n:,:n]
    eta,Y=eigh(M)
    a=geneig(L,np.diag(D))
    b=geneig(L,np.diag(D+np.r_[np.ones(n),np.zeros(N-n)]))
    assert (eta>1).sum()==((a>f*f)&(b<f*f)).sum()
    G=inv(L-f**2*np.eye(N))
    KF=2*f*G@L@G
    KT=-f*f*G@h@G
    err=0
    for j,q in enumerate(eta):
        if q<=1:continue
        x=np.r_[Y[:,j],B@K[n:,:n]@Y[:,j]]
        x/=norm(x)
        A=(x.conj()@KF@x).real
        V=(x.conj()@KT@x).real
        t=np.r_[np.repeat(1/q,n),u]
        B0=np.diag(1+t)
        idx=np.argmin(abs(geneig(L,B0)-f*f))
        mass=np.sum(abs(x.reshape(sites,n))**2,axis=1)
        assert A>0 and abs(mass.sum()-1)<1e-12
        derivatives=[]
        dx=1.e-5
        for k in range(sites):
            T=np.zeros(N);T[k*n:(k+1)*n]=dx
            der=lambda sign:sqrt(geneig(L,B0+sign*np.diag(T))[idx])
            derivatives.append((der(1)-der(-1))/(2*dx))
        tw=lambda sign:sqrt(geneig(L+sign*dx*h,B0)[idx])
        vel=(tw(1)-tw(-1))/(2*dx)
        err=max(err,norm(np.array(derivatives)+mass/(A*t[::n]**2)),abs(vel+V/A))
        assert abs(mass[0]/(-derivatives[0])-A/q**2)<1e-5
        assert abs(mass[0]*abs(vel)/(-derivatives[0])-abs(V)/q**2)<1e-5
    print('active crossings and max velocity/mark derivative error',(eta>1).sum(),err)
    assert err<1e-7 and (eta>1).sum()>0
def sparse():
    # Check positive index comparison after separating deterministic
    # large singular values from summable small links.
    N=8;n=4
    D=np.stack([herm(n)+np.eye(n) for _ in range(N)])
    K=np.zeros((N*n,N*n),complex)
    R=np.zeros_like(K)
    eps=np.zeros(N)
    rank=0
    for i in range(N):
        j0=slice(n*i,n*(i+1))
        K[j0,j0]=D[i]
        for j in range(i):
            j1=slice(n*j,n*(j+1))
            T=cm(n,n)*.006/abs(i-j)**2
            if j==2 and i==4:T*=100
            K[j0,j1]=T;K[j1,j0]=T.T.conj()
            c=.025/abs(i-j)**1.3
            eps[i]+=c;eps[j]+=c
            a,b,v=np.linalg.svd(T,full_matrices=False)
            R[j0,j1]=(a*(b*(b>c)))@v
            R[j1,j0]=R[j0,j1].T.conj()
            rank+=2*(b>c).sum()
            assert (b>c).sum()<=sum(b**s)*c**(-s)
    cost=0
    for _ in range(200):
        z=1/rng.random(N)
        nK=(eigvalsh(K-np.diag(z.repeat(n)))>0).sum()
        d=eigvalsh(D)-z[:,None]
        cost=max(cost,abs((d>0).sum()-nK))
        assert abs(nK-(d>0).sum())<=rank+(abs(d)<=eps[:,None]).sum()
    print('difference of indices, rank budget, largest residual row bound',cost,rank,max(eps))
    # Sample test on counting error between two orders of thickness.
    assert max(eps)<.25
def sizes():
    a=1.
    for n in range(16,1024):
        r=n//8
        assert 2*r+1<n and r>=n/16
        assert 2*a*r/3>=a*n/24-1e-14
        assert (a-.75*a/3)*r>=3*a*n/64-1e-14
    assert 8/255<.125 and 16/255<.125
    print('twist rates and positive-tail bound passed')
if __name__=='__main__':
    twosite();schur();sparse();sizes()
