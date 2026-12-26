"""Pilot for exact matching of low Fourier entries by smooth striped binary profiles."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigvalsh,eigh,solve
from scipy.linalg import block_diag
from itertools import product
rng=np.random.default_rng(717021)
pi=np.pi
def cutoff(j,J):
    return np.maximum(0,np.minimum(1,2-abs(j)/J))
def solve_layers(J,N,v,tests=False):
    x=2*pi*np.arange(N)/N
    j=np.arange(-2*J+1,2*J)
    keep=cutoff(j,J)
    K=len(j)
    c=np.exp(-1j*np.outer(x,j))
    # Starting data v=numerator /2 after smooth convolution. Add 1/2.
    base=.5+v/2
    def corr(f):
        z=0.
        for k in range(1,9):
            from math import factorial
            p=2*k
            y=f**(p+1)
            z=z+(((y@c)/N*(keep*(-1)**k*(j*pi/N)**p/factorial(p+1)))@c.conj().T).real
        return z
    f=base.copy()
    first=norm(corr(f).ravel(),np.inf);ratio=0
    for _ in range(12):
        g=base-corr(f)
        err=np.max(abs(g-f))
        if err<1.e-14:break
        if np.max(abs(f-base))>0:ratio=max(ratio,err/prev)
        f=g;prev=err
    coeff=2*np.stack([np.mean(f*np.sinc(jj*f/N)*c[:,i],axis=-1) for i,jj in enumerate(j)],axis=-1)-(j==0)
    loss=np.max(abs((coeff-v@c/N)[...,abs(j)<=J]))
    if tests:
        print('J',J,'N',N,'f %.5f...%.5f initial %.5g contraction %.5g low error %.3g'%(f.min(),f.max(),first,ratio,loss))
    assert loss<1.e-12 and f.min()>.24 and f.max()<.76
    return f
def pilot():
    n=30;J=2;N=19
    x=np.arange(N)*2*pi/N
    y=2*pi*np.arange(n)/n
    v=.15*np.cos(x)+.09*np.sin(y[:,None,None]+y[None,:,None])+.08*np.cos(2*y[None,:,None])
    f=solve_layers(J,N,v.reshape(-1,N),True).reshape(n,n,N)
    def coeff(l):
        m=np.mean(2*f*np.sinc(l*f/N)*np.exp(-1j*l*x),axis=2)-(l==0)
        a=np.mean(v*np.exp(-1j*l*x),axis=2)
        if abs(l)>2:a*=0.
        return np.array([np.fft.fft2(b)/n**2 for b in [a,m]])
    j=np.array(list(product(range(-1,2),repeat=3)))
    for a in [.09,.31]:
        k=np.array([a,-.11,.04])
        p=j+k
        vec=np.concatenate([j[norm(p,axis=1)<=1.36],j[norm(p,axis=1)>1.36],j+[N,0,0],j-[N,0,0],j+[2*N,0,0],j-[2*N,0,0]])
        nlow=np.sum(norm(p,axis=1)<=1.36)
        M=np.stack([coeff(l) for l in range(-4*N-2,4*N+3)],axis=1)
        d=(vec[:,None,:]-vec[None,:,:])
        W=M[:,d[:,:,0]+4*N+2,d[:,:,1]%n,d[:,:,2]%n]
        assert np.max(abs((W[1]-W[0])[:nlow,:nlow]))<1.e-12
        physical=vec+k
        delta=.34
        for b in [1,3]:
            if b==1:
                L=np.diag(norm(physical,axis=1)**2-1);mask=np.arange(len(vec))<nlow
                V=W
            else:
                L=block_diag(*[(q@q-1)*np.eye(3)-np.outer(q,q) for q in physical])
                V=np.kron(W,np.eye(3))
                ds,us=eigh(L)
                mask=(ds>-.99999999)&(ds<=1.36**2-1)
                L=np.diag(ds);V=us.T@V@us
            inv=1/min(abs(L.diagonal()[~mask]))
            C=L[mask][:,mask]-delta*V[0][mask][:,mask]
            assert norm((L-delta*V[1])[mask][:,mask]-C)<1.e-9
            results=[]
            for index in [0,1]:
                D=V[index]
                assert norm(D,2)<1.000001
                H=L-delta*D
                ev=eigvalsh(H)
                near=abs(ev).min()
                inner=abs(eigvalsh(C)).min()
                # Add the exterior free inverse to an inner eigenvector.
                q,T=eigh(C)
                u=np.zeros(len(L),complex)
                u[mask]=T[:,abs(q).argmin()]
                u[~mask]=delta*(D@u)[~mask]/L.diagonal()[~mask]
                err=norm(H@u)
                assert near<=err/norm(u)+1.e-9 and err<=inner+inv*delta**2+1.e-9
                print('k %.2f field %d binary %d inner %.7g actual %.7g extra max %.6g residual %.7g'%(a,b,index,inner,near,inv*delta**2,err))
                results.append(near)
    # nonlinear corrugation slopes at adjacent transverse points
    print('sample slopes in layer units',np.round([norm(np.diff(f,axis=j).ravel(),np.inf)*n/(2*pi) for j in [0,1]],7))
def kernel():
    worst=0.
    for J in [1,2,4,13,64,180]:
        N=1000*J
        j=np.arange(-2*J,2*J+1)
        d=np.arange(1,N//2+1)
        for k in range(1,9):
            p=2*k
            values=cutoff(j,J)*(j/(2*J))**p
            dd=np.diff(np.pad(values,(1,1)),2)
            K=np.zeros(N);K[j%N]=values
            T=np.fft.ifft(K)
            u=np.sum(abs(T))
            assert u<=100*(p+1)**2
            assert max(abs(T))<=5*J/N and norm(dd,1)<=10*(p+1)**2/J
            assert max(abs(T[d])*(4*d/N)**2)<=norm(dd,1)/N+1.e-12
            worst=max(worst,u)
    print('max discrete multiplier l1 %.6g'%worst)
    for J in [2,10]:
        n=1000*J
        x=np.arange(n)*2*pi/n
        v=.21*np.cos(J*x)+.09*np.sin(x)
        f=solve_layers(J,n,v,True)
        g=solve_layers(J,n,v+.0001)
        assert max(abs(g-f))<=.0001
    from math import factorial
    q=2*pi/1000
    c=sum(100*(2*k+1)**2*q**(2*k)/factorial(2*k) for k in range(1,20))
    print('contraction estimate %.8f'%c)
    assert c<.02
if __name__=='__main__':
    pilot();kernel();print('PASS')
