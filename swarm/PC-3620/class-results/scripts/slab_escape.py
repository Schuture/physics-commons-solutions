"""Leakage to large axial and transverse transfers in the localized count."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm, eigh, svd
from scipy.linalg import null_space

rng=np.random.default_rng(26025)
def herm(n):
    m=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    m=m+m.conj().T
    return m/norm(m,2)

def algebra(delta, rank):
    Y=np.log(2/delta)
    t=2*delta**2
    N=int(np.ceil(4*Y)); r=N+5; n=(N+4)*r
    group=np.arange(n)//r
    a=rng.uniform(-.7,.7,n)
    a[:r]=rng.uniform(-t/4,t/4,r)
    a[r::r]=.975*t
    F=a+delta*rng.uniform(-1.,1.,n)
    M=abs(a)+t; R=1/np.sqrt(M)
    chi=abs(a)<t
    Z=np.where(chi,0.,M/a)
    P=group<=N+1
    X=herm(n)
    X[abs(group[:,None]-group[None,:])>1]=0.
    X*=.04/norm(X,2)
    # Perturbation bounded before introduction of the two weights.
    tmp=1/np.sqrt(1+abs(a)/delta)
    X=X*tmp[:,None]*tmp[None,:]
    X[0,0]+=.13
    X[~P,~P]+=delta/M[~P]
    H1=np.diag(a)+X/R[:,None]/R[None,:]
    U=np.zeros_like(X)
    # Rare long transfer to two exterior blocks, both near and far off shell.
    U[-r:,:r]=1.e-6*herm(r)
    if rank:
        U[-r:,1]+=rng.normal(size=r)/np.sqrt(r)
        U[-r,1]=1.
    U[:r,-r:]=U[-r:,:r].conj().T
    H=H1-delta*U
    assert norm(H-np.diag(F),2)<30*delta
    Q=delta/(abs(F)+delta)
    C=delta*Q[:,None]*U*R
    def constraints(A,h):
        u,s,vh=svd(A,full_matrices=False)
        use=s>h
        assert use.sum()<=((s/h)**2).sum()+1.e-12
        return vh[use]
    B1=constraints(X[P,:][:,P],1./16)
    B2=constraints(C[:,P],np.sqrt(t)*.001)
    f=np.eye(n,dtype=complex)[:,:r]
    fs=[]; cond=[]
    for i in range(N+1):
        assert norm(f[group>i])<1.e-14
        cond+=[B1@f[P],B2@f[P]]
        fs.append(f)
        f=-Z[:,None]*(X@f)
    ker=null_space(np.vstack(cond),rcond=1.e-12)
    assert ker.shape[1]>0
    f=np.stack([m@ker[:,0] for m in fs])
    for j,w in enumerate(f):
        assert norm(w)<=8.**(-j)+1.e-13
        assert norm(C@w)<=np.sqrt(t)*.001*norm(w)+1.e-13
    total=f.sum(axis=0)
    v=R*total
    assert norm(v)>=np.sqrt(.75/t)
    assert norm(H1@v)<np.sqrt(t)
    J=np.where(abs(F)>delta,1./F,0.)
    assert np.max(abs(1-F*J)/Q)<=2.
    assert np.max(abs(delta*J)/Q)<=2.
    vh=v+delta*J*(U@v)
    defect=H1@v-delta*(1-F*J)*(U@v)+delta*(H-np.diag(F))@(J*(U@v))
    err=norm(H@vh-defect)
    assert err<1.e-11
    assert norm(H@vh-H1@v)<=62*norm(C@total)+1.e-11
    assert norm(vh-v)<=2*norm(C@total)/delta+1.e-12
    assert norm(H@vh)<1.1*np.sqrt(t) and norm(vh)>.8/np.sqrt(t)
    print('N',N,'ranks',len(B1),len(B2),'remaining',ker.shape[1],
          'identity %.2g relative residual/t %.6g'%(err,norm(H@vh)/norm(vh)/t))

def weighted(d):
    # One averaged end, weight on the other end, in a small moving cell.
    n=14; t=1.4*d*d; y=np.log(2/d)
    L=d*2.**np.arange(0,14)
    absf=rng.uniform(.51,.98,n)*L
    F=rng.choice([-1,1],n)*absf
    Q=d/(absf+d)
    u=herm(n)
    B=np.diag(F)-d*herm(n)
    velocity=rng.uniform(1.95,2.05,n)
    # Positive one-dimensional quadrature for the column weight average.
    x=np.linspace(-10*d,10*d,16385)
    avg=np.zeros_like(B)
    for box in np.array_split(x,65):
        A=B+box[:,None,None]*np.diag(velocity)
        en,E=np.linalg.eigh(A)
        avg+=((E/(abs(en[:,None,:])+t))@E.swapaxes(1,2).conj()).sum(axis=0)/len(x)
    cost=(d*Q)[:,None]*u
    meas=np.trace(cost@avg@cost.conj().T).real
    bound=(abs(u)**2*(d/L)[:,None]**2/L[None,:]).sum()*d*d*y*n*4
    assert meas<bound and np.max(avg.diagonal().real*L/y)<3.
    print('delta',d,'averaged one-sided rescaled maximum %.5g'%np.max(avg.diagonal().real*L/y),
          'combined ratio %.5g'%(meas/bound))
    # Exact rectangular upper integral in the squared-radius variables.
    for length in [.009,.21,1.,1.99999,2.00001]:
        raw=(2*np.pi*L[:,None]*L[None,:]/length)
        m=raw*(d/L)[:,None]**2/L[None,:]
        assert m.max()<=2*np.pi*d/length*(1+1.e-12)
        assert m.sum()<=4*np.pi*d*n/length*(1+1.e-12)
def geo():
    unit=lambda x:x/norm(x,axis=-1)[:,None]
    for y in (10.,100.,1.e4):
        h=1.e-4/y
        b=h*h/1000
        assert (np.ceil(4*y)+1)*5*h<.01
        n=40000
        p=unit(rng.normal(size=(n,3)))*np.sqrt(1+b*rng.uniform(-1.,1.,n))[:,None]
        p=p[(p[:,2]**2>.19)&(p[:,2]**2<.61)]
        alt=unit(rng.normal(size=(len(p),2)))*norm(p[:,:2],axis=1)[:,None]
        for r in (np.c_[alt,p[:,2]],p*np.array([1.,1.,-1.])):
            x=unit(r+h*.4*unit(rng.normal(size=r.shape)))
            q=p-x
            assert np.max(np.minimum(abs(q[:,2]),norm(q[:,:2],axis=1)))<h
            assert np.max(abs(p[:,2]**2-x[:,2]**2))<3*h
            assert norm(q,axis=1).max()<2-h
        q=p+unit(p+np.sqrt(h)*unit(rng.normal(size=p.shape)))
        assert np.max(abs(norm(q,axis=1)-2))<h
        assert np.min(np.minimum(abs(q[:,2]),norm(q[:,:2],axis=1)))>.7
        print('Y',y,'directions',len(p),'maximum path drift %.5g'%((np.ceil(4*y)+1)*5*h))
if __name__=='__main__':
    for d in (.005,.002):
        for j in (0,1):
            algebra(d,j)
    for d in (1.e-5,3.e-5,7.e-5):
        weighted(d)
    geo()
    print('PASS')
