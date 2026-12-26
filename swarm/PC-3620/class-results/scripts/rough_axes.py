"""Test spectral tails under deformations and the exponents in the period argument."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(86133)
def B_result(beta):
    # Lacunary real sums approximate a rough profile.
    A=np.array([2.**j for j in range(16)])
    j=np.array([np.roll([int(p),1-(i%2),1],i%3) for i,p in enumerate(A)])
    w=A**(-beta/2.)
    w=w/w.sum()
    pow=w**2*.5
    c=(norm(j,axis=1)**beta)@pow
    M=300.;m2=20.;m=.7
    U,T=[np.linalg.qr(rng.normal(size=(3,3)))[0] for _ in range(2)]
    B=(U*np.array([M,m2,m]))@T.T
    q=j@np.linalg.inv(B)
    x=norm(q,axis=1)
    X=norm(q-(q@U[:,2])[:,None]*U[:,2],axis=1)
    n=norm(j,axis=1)
    assert np.max(X*m2/n)<1+1.e-10
    assert np.max(abs(q@U[:,0])*M/n)<1+1.e-10
    L=np.array([.1,2.,20.,100.,400.,1000.,5000.,15000.])
    ratio=[]
    for J in L:
        rad=1./J
        cost=pow@(2*(1-np.sinc(2*rad*n)))
        assert cost<=50*c*rad**beta
        tail=pow[n>=J].sum()
        assert tail<=cost
        sel=n<=J
        moment=pow[sel]@(X[sel]**2)
        ratio.append([cost*J**beta/c,moment*m2**2*J**(beta-2)/c])
    print('rough beta',beta,'max translation & moment ratios',np.max(ratio,axis=0))

def check(beta):
    n=400000
    d=np.exp(rng.uniform(-80.,-1.,n))
    K=np.exp(rng.uniform(-1.,2.,n))
    T=d**(-.75/beta)
    m=T*np.exp(-rng.uniform(0.,25.,n))
    M=d**(-1./beta)*np.exp(-rng.uniform(0.,5.,n))
    per=(1+K)*(T/m)**(beta*.5)
    C=np.exp(rng.uniform(0.,6.,n))
    x=np.sqrt(C*per)*rng.random(n)**.25
    length=1/(x*d)
    middle=np.maximum(m,np.pi*length**3/(6*m*M))
    ok=(M>=middle)
    assert ok.any()
    # Test eliminating the unknown shortest period from the aperture.
    budget=d**-.5*T**(1-.5*beta)/middle
    y=(m/T)**(1.-.75*beta)
    bound=2*(C*(1+K))**1.5*y*d**(23./8-2.5/beta)
    assert (budget[ok]<=bound[ok]*(1.+1.e-12)).all()
    assert np.all(bound<=2*(C*(1+K))**1.5*(1.+1.e-12))
    print('beta %.8g admitted %d, ratio %.6g, exponent %.9g'%(
          beta,ok.sum(),np.max(budget[ok]/bound[ok]),23./8-2.5/beta))
    # A reference Fourier tail on dyadic bins. The number of bins is enlarged
    # so the sum never reaches the cutoff from below by accident.
    s=np.arange(130)[None,:]
    t=T[:100,None]
    J=t*2.**(-s)
    good=J>=.5
    mass=np.where(good,J**(-beta),0.)
    ratio=((J**2*mass).sum(axis=1)/t[:,0]**(2-beta))
    assert ratio.max()<=2.00001
    print('  dyadic projected moment max %.6g'%ratio.max())

if __name__=='__main__':
    for beta in (20/23,.9,1.):
        check(beta)
        B_result(beta)
    print('PASS')
