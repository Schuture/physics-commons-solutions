"""Small tests of the independent-sign argument, union bounds and energy rescaling."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from itertools import product
from math import ceil, log
import numpy as np
from numpy.linalg import eigh, norm
rng=np.random.default_rng(371311)
def experiment(m):
    # pixel perturbation of a deterministic slow periodic background
    n=4*m
    x=np.arange(n)
    phase=2*np.pi*x/n
    F=np.exp(1j*np.outer(x,phase))/np.sqrt(n)
    G=np.zeros((n,n),complex)
    kinetic=4*np.sin(phase/2)**2
    U=.2*np.cos(phase)+.1*np.sin(2*phase)
    for j in range(20):
        mask=((x+j)%n)<n//2
        H=(F*kinetic)@F.conj().T-np.eye(n)-np.diag(.15*U)
        P=F[:,mask]@F[:,mask].conj().T
        d,v=eigh(H+P@H@P)
        G+=(v/(abs(d)+.008))@v.conj().T/20
    r=m*2-1
    z=np.arange(n)
    dist=np.abs((z[:,None]-z[None,:]+n//2)%n-n//2)
    G*=np.maximum(1-dist/r,0)
    B=np.zeros((n,m))
    B[x,x//4]=.4*np.sin(phase+.23)
    Q=B.T@(abs(G)**2)@B/n
    d,v=eigh(Q)
    assert min(d)>-1.e-8
    assert np.trace(Q)<=7*max(np.diag(G).real)**2
    signs=np.array(list(product([-1.,1.],repeat=m)))
    W=signs@B.T
    covariance=W.T@W/len(W)
    assert norm(covariance[dist>3])<1.e-10
    direct=np.einsum('si,ij,sj->s',W,abs(G)**2,W)/n
    assert np.max(abs(direct-np.einsum('si,ij,sj->s',signs,Q,signs)))<1.e-10
    assert abs(np.mean(direct)-d.sum())<1.e-10
    ratios=[]
    for p in [1,2,5,10]:
        mv=np.mean(abs(signs@v)**(2*p),axis=0)
        assert max(mv)<=(2*p)**p+1.e-9
        moment=np.mean(direct**p)
        jensen=d.sum()**(p-1)*np.sum(d*mv)
        assert moment<=jensen*(1+1.e-10)
        ratios.append(moment**(1/p)/(2*p*d.sum()))
        assert max(ratios)<1
        assert np.mean(direct>=8*p*d.sum())<=4.**(-p)
    print('pixels %2d Q mean %.6f max/mean %.5f normalized moment ratios'%(m,d.sum(),max(direct)/d.sum()),np.round(ratios,5))
def rescale():
    for delta in [.5,.1,.01,.001]:
        Y=log(2/delta)
        n=ceil(delta**-2)
        p=ceil(20*Y)
        assert (n+1)*4.**(-p)<delta**10
        for width in [delta**2*5,delta*.5,delta]:
            mu=1+rng.random(10000)
            grid=1+np.round((mu-1)*n)/n
            free=mu*width/2-abs(grid-mu)
            if width>=4*delta**2:assert min(free/grid)>=width/8
            assert min(grid)>=1 and max(grid)<=2
        print('delta %.3g grid %d p %d union/delta^10 %.5g'%(delta,n+1,p,(n+1)*4.**(-p)*delta**-10))
if __name__=='__main__':
    for m in (3,6,12):experiment(m)
    rescale()
    print('PASS')
