"""Two spectral scales on the input and output of an exceptional transfer."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm,eigh,svd
from scipy.linalg import null_space
rng=np.random.default_rng(834)
def herm(n):
    m=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    m=m+m.conj().T
    return m/norm(m,2)
def weight(A,t):
    e,U=eigh(A)
    return (U/np.sqrt(abs(e[None,:])+t))@U.conj().T
def n(X):return np.minimum(1,svd(X,compute_uv=False)**2).sum()
def matrices(delta):
    t=2*delta**2; Y=np.log(2/delta)
    N=12
    ratios=[]
    for _ in range(80):
        D=herm(N)
        u,vec=eigh(D)
        u-=u[N//2]
        D=(vec*u)@vec.conj().T
        U=herm(N)
        H=D+delta*(herm(N)+U)
        rho=max(t,.34*delta*rng.random())
        RD=weight(D,rho)
        RH=weight(H,rho)
        R=weight(D,t)
        Q=RH@np.linalg.inv(RD)
        J=RD@(H-D)@RD
        left=delta*RH@U@R
        ref=delta*RD@U@R
        assert norm(Q@ref-left)<=1.e-8
        assert norm(ref)<=delta*norm(R@U@R)+1.e-9
        rank=(svd(Q,compute_uv=False)>16*np.sqrt(Y)).sum()
        assert rank<=1280*Y**2*n(J)
        for c in [.1,.01,.001]:
            r=(svd(left,compute_uv=False)>c*np.sqrt(t/rho)).sum()
            assert r<=rank+256*Y*rho/t*norm(ref)**2/c**2
            ratios.append((r/(n(J)+rho/t*norm(ref)**2),norm(Q,2)))
    print('delta %.6g max rank over charges %.6g max weight change %.6g'%(delta,*np.max(ratios,axis=0)))
def recurrence(delta,rho_factor):
    N=9;r=14;t=delta**2
    rho=rho_factor*t
    n=(N+4)*r;group=np.arange(n)//r
    a=rng.uniform(-.5,.5,n)
    a[:r]=rng.uniform(-t/4,t/4,r)
    a[r::r]=.95*t
    M=abs(a)+t
    R=1/np.sqrt(M)
    chi=abs(a)<t
    Z=np.where(chi,0.,M/a)
    P=group<=N+1
    X=herm(n)
    X[abs(group[:,None]-group[None,:])>1]=0.
    X*=.04/norm(X,2)
    X[0,0]+=.14
    X[~P,~P]+=delta/M[~P]
    H1=np.diag(a)+X/R[:,None]/R[None,:]
    U=np.zeros_like(X)
    U[-r:,:r]=1.e-8*herm(r)
    U[-r:,1]+=rng.normal(size=r)/np.sqrt(r)
    U[-r,1]=1.
    U[:r,-r:]=U[-r:,:r].conj().T
    H=H1-delta*U
    RH=weight(H,rho)
    C=delta*(RH@U)*R
    def constraints(A,h):
        u,s,vh=svd(A,full_matrices=False)
        return vh[s>h]
    B1=constraints(X[P,:][:,P],1/16)
    B2=constraints(C[:,P],.001*np.sqrt(t/rho))
    f=np.eye(n,dtype=complex)[:,:r]
    fs=[];cond=[]
    for i in range(N+1):
        assert norm(f[group>i])<1.e-13
        fs.append(f)
        cond+=[B1@f[P],B2@f[P]]
        f=-Z[:,None]*(X@f)
    ker=null_space(np.vstack(cond),rcond=1.e-12)
    assert ker.shape[1]>0
    f=np.stack([v@ker[:,0] for v in fs])
    v=R*f.sum(axis=0)
    assert norm(H1@v)<np.sqrt(t)
    assert norm(v)>=np.sqrt(.75/t)
    assert norm(RH@(delta*U@v))<.002*np.sqrt(t/rho)
    # Instead of assuming a gap, project on actual modes of |H|>=4t
    e,h=eigh(H)
    sel=abs(e)>=4*t
    high=h[:,sel]
    hi=norm(high.conj().T@v)
    assert max(np.sqrt(abs(e[sel])+rho)/abs(e[sel]))<=np.sqrt(rho)/t
    assert hi<=norm(H1@v)/(4*t)+norm(RH@(delta*U@v))*np.sqrt(rho)/t+1.e-10
    assert hi<.4*norm(v)
    print('rho/t %g remaining %d weighted leakage %.6g high fraction %.6g'%(
        rho/t,ker.shape[1],norm(RH@(delta*U@v))/np.sqrt(t/rho),hi/norm(v)))
def balance():
    n=400000
    delta=10.**rng.uniform(-60,-4,n)
    Z=rng.random(n)**3
    W=rng.random(n)**3
    B=delta**(-1/3)*rng.random(n)
    budget=delta**2*(1+B)+delta**1.5*Z*W
    t=budget
    rho=np.maximum(t,delta*W**2/64.)
    assert max(delta**3*W**2/(rho*delta**2))<=64*(1+1.e-12)
    assert max(delta**2*rho*Z**2/(t*budget))<2
    # Shape estimates with m <= 1/delta and the bound on all periods.
    C=10.**rng.uniform(0,6,n)
    m=delta**-1*10.**rng.uniform(-26,0,n)
    x=np.sqrt(C*(delta*m)**(-1/3))*rng.uniform(.05,1,n)
    L=1/(x*delta)
    low=np.pi*L**3/(6*m)
    bound=.5*delta**-2*C**(-1.5)*(delta*m)**(-.5)
    assert max(bound/low)<1
    w=low**.5*rng.uniform(1.,30.,n)
    u=low/w
    eta=.0001/np.log(2/delta)
    d0=10.**rng.uniform(-2,2,n)
    E=np.sqrt(delta)*rng.uniform(.1,2,n)
    Z=np.minimum(1,np.sqrt(d0)*(eta*w)**(-1/3)+E)
    W=np.minimum(1,np.sqrt(d0)*(u*np.sqrt(delta))**(-1/3)+E)
    assert max(Z*W/(2*d0*eta**(-1/3)*C**.5*np.sqrt(delta)+2*E))<=1
    assert max(Z/(2*np.sqrt(d0)*eta**(-1/3)*C**.25*delta**(1/3)+E))<=1
    print('volume lower ratio %.6g product ratio %.6g'%(max(bound/low),max(Z*W/(2*d0*eta**(-1/3)*C**.5*np.sqrt(delta)+2*E))))
if __name__=='__main__':
    for delta in [.03,.0002,1.e-5]:matrices(delta)
    for c in (1.,10.,1000.):recurrence(.001,c)
    balance()
    print('PASS')
