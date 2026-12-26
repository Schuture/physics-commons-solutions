"""Product Fourier tests for the sign of a sum of cosines."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
from scipy.special import sici,j0,j1
from itertools import product
from math import factorial,log,ceil
rng=np.random.default_rng(6072615)
def finite():
    for m,n in [(2,64),(3,36),(4,22),(5,14)]:
        a=np.cos(2*np.pi*np.arange(n)/n)
        S=0.
        for j in range(m):
            shape=[1]*m;shape[j]=n;S=S+a.reshape(shape)
        u=.25
        U=2/np.pi*sici(u*S)[0]
        err=np.mean((np.sign(S)-U)**2)
        assert err<=np.mean(np.minimum(4,4/(u*S+1.e-30)**2))
        cr=np.fft.fftn(U)/n**m
        assert abs(norm(cr)**2-np.mean(U**2))<1.e-10
        order=np.minimum(np.arange(n),n-np.arange(n))
        y=0; h=0
        for j in range(m):
            shape=[1]*m;shape[j]=n
            h=h+(order.reshape(shape)==1).astype(int)
            y=y+(order.reshape(shape)>0).astype(int)
        e0=np.sum(abs(cr[h==0])**2)
        e1=np.sum(abs(cr[y>m/2])**2)
        assert e0<1/m**2 and e1<4.*(.5)**max(1,m//2)
        assert np.max(abs(cr-np.swapaxes(cr,0,1)))<1.e-12
        print('Fourier dimensions %d sign discrepancy %.5f omitted first %.5g large support %.5g'%(m,err,e0,e1))
        # Exact projection norms at fixed s on truncated grids
        for s in [.025,.15,.25]:
            W=np.exp(1j*s*S)
            p=np.fft.fftn(W.imag)/n**m
            a=np.mean(np.cos(s*np.cos(2*np.pi*np.arange(n)/n))**2)
            b=np.mean(np.sin(s*np.cos(2*np.pi*np.arange(n)/n))**2)-2*j1(s)**2
            b=max(b,0.)
            pred=((a+b)**m-(a-b)**m)/2
            assert abs(pred-np.sum(abs(p[h==0])**2))<1.e-12
            assert pred<=m*s**6/36*(1-.1*s*s)**(m-1)+1.e-12
            assert norm(p[y>m/2])**2<=(2*s)**m
def continuous():
    for m in [8,64,256,1024]:
        X=np.zeros(40000)
        for i in range(m):X+=np.cos(rng.uniform(0,2*np.pi,len(X)))
        ratio=np.mean(abs(X)<=1)*np.sqrt(m)
        assert ratio<3.
        val=2/np.pi*sici(X/4)[0]
        err=np.mean((np.sign(X)-val)**2)
        assert err<100/np.sqrt(m)
        c=np.mean(abs(X))/np.sqrt(m)
        assert c>=.2
        print('m %d small-ball normalized %.6f sign error normalized %.5f mean abs/sqrt(m) %.6f'%(m,ratio,err*np.sqrt(m),c))
        s=np.linspace(.0001,.25,15000)
        # stable estimate via integral for sin-s*cos before orthogonal projection
        assert np.max(abs(1-j0(s)-s*s/4)-s**4/48)<1.e-12
        assert np.min(j1(s)/s)>.4
        b=np.sqrt(m)/6*s**3*(1-.1*s*s)**((m-1)/2)
        norm0=np.trapezoid(b/s,s)
        normmany=np.trapezoid((2*s)**(m/2)/s,s)
        assert norm0<100/m and normmany<5/np.sqrt(m)
        N=ceil(20*log(2*m))
        assert m*2/factorial(N+1)<m**-4
def masking():
    # No low-order relation modulo an extra period, without requiring distinct primes.
    m=3;g=7;N=1;den=g**m
    q=g**np.arange(m)
    n=np.array(list(product(range(-N,N+1),repeat=m)))
    l=(n@q)%den
    assert len(set(l))==len(n)
    t=np.arange(den)*2*np.pi/den
    X=t[:,None]*q+rng.uniform(size=m)
    S=np.cos(X).sum(axis=1)
    # Exact conditional Fourier orthogonality and common envelope
    c=rng.normal(size=len(l))+1j*rng.normal(size=len(l))
    coeff=np.exp(1j*X@n.T)
    a=np.mean(abs(coeff@c)**2)
    assert abs(a-norm(c)**2)<1.e-10
    # Counting over partial permutations without replacement
    z=rng.normal(size=(7,3))
    ns=np.array([1,0,0,0,0,-2,3])
    for k in range(6):
        d=rng.permutation(7)
        free=np.setdiff1d(np.arange(7),d[[5,6]])
        b=z[d[5]]*(-2)+3*z[d[6]]
        y=np.exp(-norm(z+b,axis=1)**2/4)
        assert np.mean(y[free])<=2*np.mean(y)
    print('independent characters %d cyclic dimension %d diagonal error %.3g'%(len(n),den,abs(a-norm(c)**2)))
if __name__=='__main__':
    finite();continuous();masking();print('PASS')
