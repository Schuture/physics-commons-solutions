"""Clipped phase equation in formal Fourier labels, including aliases and high tails."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
from scipy.signal import fftconvolve
rng=np.random.default_rng(3711002)

def L(J,d):
    return 1+np.log(J) if d==3 else 2*np.sqrt(J)

def angle(d):
    z=rng.normal(size=(75000,d))
    z/=norm(z,axis=1)[:,None]
    r=1/np.sqrt(2)
    ratios=[]
    for h in [.00001,r,2*r-.002,2*r,2*r+.005,20.]:
        u=np.abs(h+2*r*z[:,0])
        for J in (3.,40.,500.):
            gamma=1 if d==3 else .5
            ratios.append([np.mean(u<1/J)*J**gamma,np.minimum(1/u,J).mean()/L(J,d)])
    mx=np.max(ratios,axis=0)
    print("angular",d,"maximum ratios",mx)
    assert np.max(mx)<1.

def mesh(r,m):
    t=np.arange(-m,m+1)
    return np.stack(np.meshgrid(*([t]*r),indexing='ij'),axis=-1)
def fourier_square(g):
    return sum(fftconvolve(gi,gi,mode="full") for gi in g)

def test(B, J, mode):
    r,d=B.shape; m=8 if r==2 else 5
    idx=mesh(r,m)
    idx2=mesh(r,2*m)
    pos=[slice(m,3*m+1)]*r
    crop=tuple(pos)
    if mode=="product":
        def cost(p):
            return np.exp(abs(p)@np.linspace(.26,.31,r))
    else:
        def cost(p):
            return np.exp(.24*np.max(abs(p),axis=-1)**.8)
    W=cost(idx); W2=cost(idx2)
    z0=(m,)*r
    nz=np.max(abs(idx),axis=-1)
    f=(rng.normal(size=W.shape)+1j*rng.normal(size=W.shape))*.3**(nz+np.sum(abs(idx),axis=-1)*.15)
    f=f+np.flip(f).conj()
    f[z0]=0.
    phys=idx@B
    a=norm(phys,axis=-1)
    f[a==0]=0.
    f/=np.sum(abs(f))
    F=np.sum(W*abs(f)); gamma=1 if d==3 else .5
    R=np.exp(.4)
    tail=np.sum(abs(f[W>=R]))
    C=F*L(J,d)
    delta=.95/(64*J*C)
    # In this stress test use a larger set of protected small labels than
    # guaranteed by the counting criterion, looking for an actual direction.
    found=False
    for _ in range(8000):
        k=rng.normal(size=d); k/=norm(k)
        proj=(phys@k)/np.maximum(a,1.e-100)
        discr=a+2.*proj
        bad=(abs(discr)<1./J)&(a>0)
        cost_linear=np.sum(abs(f[bad]))
        if not np.any(bad) or np.any(bad&(W<R)) or cost_linear>=8.*J**(-gamma)*tail:
            continue
        good=~bad&(a>0)
        multiplier=np.zeros_like(phys)
        multiplier[good]=phys[good]/(a[good]*discr[good])[:,None]
        assert np.max(norm(multiplier,axis=-1))<=J*(1+1.e-12)
        def T(x):
            u=multiplier*x[...,None]
            u[a==0]=x[a==0].real[:,None]*k/2.
            return np.moveaxis(u,-1,0)
        def size(g):
            return np.sum(W*norm(g,axis=0))
        if size(T(f))>8*C: continue
        found=True
        break
    assert found
    g=np.zeros((d,)+f.shape,dtype=complex)
    last=1.
    ratios=[]
    for j in range(10):
        gg=fourier_square(g)
        assert np.sum(W2*abs(gg))<=size(g)**2*(1+1.e-9)+1.e-25
        step=T(delta*f-gg[crop])
        err=size(g-step)
        assert size(step)<=16*delta*C
        if j>0 and last>1.e-14*delta:
            assert err<=.5*last+1.e-12*delta
            ratios.append(err/last)
        last=err
        g=step
    assert err<1.e-11*delta
    gg=fourier_square(g)
    B2=gg.copy()
    B2[crop]-=delta*f
    B2[crop]+=np.sum((phys+2*k)*np.moveaxis(g,0,-1),axis=-1)
    # Terms outside the finite box all have weight >= R. This verifies
    # the same tail estimate with an additional projection at the boundary.
    B2[crop][a==0]-=1j*B2[crop][a==0].imag
    res=np.sum(abs(B2))
    bd=8.*delta*J**(-gamma)*tail+size(g)**2/R
    assert res<=bd+1.e-11*delta
    print('dimension',d,'rank',r,mode,'delta %.4g'%delta,
          'bad',np.count_nonzero(bad),'zero labels',np.count_nonzero(a==0),
          'max contraction %.5g'%max(ratios),'residual/bound %.5g'%(res/bd))
    # Aggregate formal labels that coincide, and verify the current
    # cancellation of the imaginary constant on an independent real grid.
    if r==2 and np.min([a0 for a0 in a.ravel() if a0>0])>.01:
        n=81
        ids=idx.reshape(-1,r)
        def field(c):
            arr=np.zeros((n,)*r,dtype=complex)
            arr[tuple((ids%n).T)]=c.ravel()
            return np.fft.ifftn(arr)*n**r
        coeff=np.zeros_like(f)
        coeff[a>0]=np.sum((phys*np.moveaxis(g,0,-1))[a>0],axis=1)/a[a>0]**2
        phi=field(coeff)
        current=field(np.sum((phys+2*k)*np.moveaxis(g,0,-1),axis=-1))-delta*field(f)
        current+=sum(field(component)**2 for component in g)
        mu=np.exp(2*phi.real)
        imaginary=abs(np.mean(mu*current).imag)/np.mean(mu)
        assert imaginary<=1.e-10*delta
        assert np.max(abs(current))<=2*bd+1.e-10*delta
        print('   energy-current imaginary error %.2g'%imaginary)

def exponents():
    for p in [.25,.54,.75,.95]:
        a=rng.uniform(.1,1.,6)
        a/=(2*np.sum(a**p))**(1/p)
        w=2*a**(p-1)
        tau=p/(1-p)
        C=np.exp(2**(-tau)/(1-2**(-tau)))
        assert abs(2*w@a-2)<1.e-12
        exact=np.prod((1+w**(-tau))/(1-w**(-tau)))
        assert exact<=C*(1+1.e-8)
        for d in [2,3]:
            gamma=1. if d==3 else .5
            for b in np.logspace(-30,-6,9):
                Y=np.log(np.e/b)
                J=1/(128*b*Y) if d==3 else (1/(256*b))**(2/3)
                assert 2*b*J*L(J,d)<=1/64+1.e-14
                R=(J**gamma/(8*C))**(1/tau)
                S=8*(16*b*J**(-gamma)+(32*b*L(J,d))**2)/R
                right=(3.e4*(1024*C)**(1/tau)*(b*Y)**(2+1/tau)
                       if d==3 else 2.e3*(64*C)**(1/tau)*b**(4/3+1/(3*tau)))
                assert S<=right
        print("p",p,"weighted count ratio %.5g"%(exact/C),
              "3D exponent %.5g"%(2+1/tau),"2D exponent %.5g"%(4/3+1/(3*tau)))
    for r in [1,2,3,5,10]:
        for d in [2,3]:
            gamma=1. if d==3 else .5
            J=np.logspace(1,40)
            T=(J**gamma/8.)**(1/r)/3.
            cardinal=(2*np.maximum(0,np.ceil(T)-1)+1)**r-1
            assert np.all(cardinal<=J**gamma/8.*(1.+1.e-12))
            n=np.arange(1.,1001)
            assert np.sum(((2*n+1)**r-(2*n-1)**r)/(16*3**r*(1+n)**(r+2)))<.125
    print('smooth and bounded support label counts passed')

if __name__=="__main__":
    angle(3); angle(2)
    test(np.diag([.45,1.45]),22.,'product')
    test(np.array([[.128,0.,0.],[.01,.39,0.]]),30.,'smooth')
    test(np.array([[1.e-10,0.,0.],[1.e-10,1.e-14,0.],[.07,.007,.3]]),11.,'smooth')
    test(np.array([[.15,0.,0.],[.15,0.,0.],[0.,0.,.19]]),17.,'product')
    exponents()
    print('PASS')
