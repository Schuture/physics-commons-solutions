"""Small near-axis volume, rank and spectral-weight tests.

The tube/chord thresholds are rescaled to put both kinds of terms
in the small matrices. The singular values use actual Fourier rows.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(718161)


def axes(d):
    # Polar shell mass for each fixed transfer.  Sample the exact pair
    # coordinates (squared radii and azimuth) by the spherical Jacobian.
    n=30000
    m=0.
    for L in [1.e-5,.002,.04]:
        for J in [1.e-4,.001,.025]:
            q=np.array([d*.75,-d*.5,2.-rng.uniform(0.01,1.1)*d*d])
            l=norm(q);u=q/l
            a=np.cross(u,[.1,.5,.4]);a/=norm(a)
            c=np.cross(u,a)
            s,t=rng.uniform(-1,1,(2,n))
            phase=rng.uniform(0,2*np.pi,n)
            x=1+s*L;y=1+t*J
            z=(x-y+l*l)/(2*l)
            r2=x-z*z
            p=(z[:,None]*u+np.maximum(r2,0.)[:,None]**.5*(
                np.cos(phase[:,None])*a+np.sin(phase[:,None])*c))
            a1=norm(p[:,:2],axis=1)
            a2=norm((p-q)[:,:2],axis=1)
            assert np.max(abs(a1-a2))<=d
            inside=(r2>0)&(np.minimum(a1,a2)<1.5*d)
            assert not np.any(inside&(np.maximum(a1,a2)>2.5*d))
            mass=2*np.pi*L*J/l*inside.mean()
            assert mass<=4*L*J
            m=max(m,mass/(d*d*min(L,J)))
            assert mass<=150*d*d*min(L,J)
    print('radius',d,'largest joint volume / (d^2 min(L,J)) %.6g'%m)


def weights(d,b):
    # Column and row frequencies near the two poles, constant velocity
    # pencil in a radial shift. The cutoff coupling is noncommuting.
    n=4
    a=np.array(np.meshgrid(np.arange(-n,n+1),np.arange(-n,n+1),
                           np.arange(-1,2))).reshape(3,-1).T
    p=a*np.array([d/3,d/3,b*1.5])+[0.,0.,1.]
    p=p[(norm(p[:,:2],axis=1)<1.02*d)&(abs((p*p).sum(axis=1)-1.)<4*b)]
    pp=-p
    q=(p[:,None,:]-pp[None,:,:])
    use=norm(q[:,:,:2],axis=2)<d
    w=np.unique(np.round(q[use],10),axis=0)
    value=rng.normal(size=len(w))+1j*rng.normal(size=len(w))
    value/=norm(value)
    mat=dict(zip(map(tuple,w),value))
    X=np.zeros((len(p),len(p)),complex)
    X[use]=np.array([mat[tuple(u)] for u in np.round(q[use],10)])
    A=rng.normal(size=X.shape)+1j*rng.normal(size=X.shape)
    A=A+A.conj().T
    A*=.89/norm(A,2)
    xs=np.linspace(-10*b,10*b,1101)
    t=b**2
    W=[]
    for eps in [1,-1]:
        D=(np.diag((p*p).sum(axis=1)-1.)[None,:,:]+
          xs[:,None,None]*np.diag(2*eps*p[:,2])[None,:,:]-b*(A if eps==1 else A.conj()))
        e,F=np.linalg.eigh(D)
        s=(abs(e)<b)/np.sqrt(abs(e)+t)
        R=(F*s[:,None,:])@F.conj().transpose(0,2,1)
        W.append(R)
    L=np.mean(np.linalg.svdvals(W[0]@X@W[1]).sum(axis=1))
    x=np.linalg.svdvals(X)
    ratio=L*b/(np.log(2/b)*np.sum(x))
    assert ratio<15.
    assert np.sum(x)<=np.sqrt((x>1.e-10).sum())*norm(X)+1.e-10
    assert norm(X)**2<=len(X)
    print('d, delta, labels, transfers',d,b,len(X),len(w),
          'scaled trace %.5g trace rank bound ratio %.5g'%(ratio,
                       x.sum()/(np.sqrt(len(X))*norm(X))))


def rings():
    n=500000
    d=10.**rng.uniform(-8.,-3.,n)
    d1=10.**rng.uniform(-6.,0.,n)
    t=rng.uniform(.49,1.5,n)*d1
    t1=t+rng.uniform(-1.,1.,n)*d
    d2=t1/rng.uniform(.49,1.5,n)
    ok=np.minimum(d1,d2)>1.e5*d
    assert ok.any()
    assert np.all(np.maximum(d1,d2)[ok]<4*np.minimum(d1,d2)[ok])
    assert np.all(np.maximum(t,t1)[~ok]<2.e5*d[~ok])
    # Dyadic low spectra.  The cost is bounded by d/sqrt(delta)
    delta=10.**rng.uniform(-18.,-2.,n)
    L=delta**rng.random(n);J=delta**rng.random(n)
    ratio=delta**.5*np.sqrt(d*d*np.minimum(L,J)*L*J)/(L*J*d)
    assert ratio.max()<=1.+1.e-10
    print('outer ring pairs',ok.sum(),'max radial trace ratio %.6g'%ratio.max())


if __name__=='__main__':
    for d in (.003,.01,.1):axes(d)
    for d,b in ((.1,.021),(.08,.014),(.03,.005)):weights(d,b)
    rings()
    print('PASS')
