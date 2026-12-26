"""Checks for unbounded aspect ratios, a power-dependent period estimate and the closing inequalities."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm, svd
rng=np.random.default_rng(1357165)
def axes(m):
    return np.linalg.qr(rng.normal(size=(m,m)))[0]
def data(v,n):
    # product box indicator, translated on the reference torus
    x=np.arange(-n,n+1)
    labels=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3)
    labels=labels[np.any(labels!=0,axis=1)]
    values=np.prod(v*np.sinc(v*labels),axis=1)
    D=2*(v[0]*v[1]+v[1]*v[2]+v[0]*v[2])
    return labels,values**2,D

def physical_test(v):
    m,pow,D=data(v,31)
    n=32
    x=np.arange(-n,n+1)
    points=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3)
    points=points[np.any(points!=0,axis=1)]
    for scales in [(7.,5.,4.),(28.,9.,1.),(100.,4.,.3),(670.,86.,.1)]:
        B=axes(3)@np.diag(scales)@axes(3)
        U,L,Vh=svd(B)
        M=L[0]; J=L[-1]
        short=norm(points@B.T,axis=1).min()
        # Candidate shortest obtained by truncation (no minimality certificate assumed).
        vol=abs(np.linalg.det(B))
        vol_ratio=np.pi*short**3/(6*vol)
        assert vol_ratio<=1.00001 and vol<=J*M*M*(1+1.e-9)
        q=m@np.linalg.inv(B)
        size=norm(q,axis=1)
        axis=U[:,0]
        z=q@axis
        t=norm(q-z[:,None]*axis,axis=1)
        np.testing.assert_allclose(z,(m@Vh[0])/M,atol=2.e-12,rtol=1.e-10)
        S=(pow[size<.25]/size[size<.25]).sum()
        W=pow[abs(size-2.)<.25].sum()
        assert S<=M and W*J<=2*D
        assert S*W<=4*D*(M/short)**3
        # Enlarged threshold so the directional argument probes the tail.
        h=.16
        tail=(np.minimum(t,abs(z))>h)&(size<=3.)
        assert np.all(norm(m[tail],axis=1)>h*M-1.e-9)
        assert pow[tail].sum()*h*M<=2*D
        for radius in (1/(h*M),1/J,.1,.005):
            mult=2*(1-np.sinc(2*radius*norm(m,axis=1)))
            assert mult@pow<=2*radius*D*(1.+1.e-11)
            assert mult[radius*norm(m,axis=1)>=1.].min(initial=2.)>=1.
        print('singular lengths',scales,'candidate ball fraction %.5g'%vol_ratio,
              'S/M %.5g near-2 ratio %.5g tail ratio %.5g'%(S/M,W*J/(2*D),pow[tail].sum()*h*M/(2*D)))

def balance():
    n=200000
    # Scaled period and product estimates, test constants much tighter than in proof.
    D=np.exp(rng.uniform(-6.,4.,n))
    C=np.exp(rng.uniform(0.,6.,n))
    S=np.exp(rng.uniform(-5.,15.,n))
    Z=np.exp(rng.uniform(-8.,0.,n))
    d=np.exp(rng.uniform(-17.,-2.,n))
    t=d**2*(1+Z*np.sqrt(np.minimum(S,1/d)))
    cost=np.where(S>=1/d,d**2+d**3*Z**2/t,
                  d**2*(1+S/np.maximum(1,np.sqrt(S)/Z)+Z**2*np.maximum(1,np.sqrt(S)/Z)))
    assert np.max(cost/t)<=4.
    x=np.exp(rng.uniform(-4.,20.,n))
    Lmax=np.exp(rng.uniform(-4.,0.,n))/d
    Lper=1./(d*x)
    Lmin=(np.pi/6)*Lper**3/Lmax**2
    possible=Lmin<=Lmax
    q=np.sqrt(2*D*Lmax/Lmin)*rng.random(n)
    assert np.max(q/(2*np.sqrt(D)*x**1.5))<1.
    used=possible&(x*x<=C*(1+q))
    xb=C**2*(1+2*np.sqrt(D))**2
    wfac=C**3*(1+2*np.sqrt(D))**4
    assert np.max(x[used]/xb[used])<=1.
    assert np.max((1+q[used])/wfac[used])<=1.
    # Common-cell L2 errors of size K*sqrt(delta).
    K=rng.uniform(0.,10.,n)
    admissible=possible&(np.maximum(Lmax,1.)<=1./d)
    P2=(4*D/Lmin+2*K**2*d)
    U=np.sqrt(P2*Lmax)
    assert np.all(U[admissible]<=3*np.sqrt(D[admissible])*x[admissible]**1.5+2*K[admissible])
    Lbound=1+3*np.sqrt(D)+2*K
    active=admissible&(x*x<=C*(1+U))
    assert np.all(x[active]<=(C*Lbound)[active]**2)
    assert np.all((1+U)[active]<=(C**3*Lbound**4)[active])
    print('with additional L2 error: tested',active.sum(),'period maximum %.6g'%np.max((x/(C*Lbound)**2)[active]))
    print('admitted',used.sum(),'cost/t max %.7g'%np.max(cost/t),
          'period max %.7g'%np.max(x[used]/xb[used]),
          'width max %.7g'%np.max((1+q[used])/wfac[used]))
if __name__=='__main__':
    physical_test(np.array([.15,.37,.51]))
    physical_test(np.array([.88,.64,.91]))
    balance()
    print('PASS')
