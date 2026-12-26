"""Tests of positive shifted majorants, local estimates and ensemble comparisons."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.linalg import eigh, block_diag
from sector_curved import frame, rotation
rng=np.random.default_rng(529100)
def herm(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    h=x+x.conj().T
    return h/norm(h,2)
def g(H,t):
    d,u=eigh(H)
    return (u/(t+np.abs(d)))@u.conj().T
def root(H):
    d,u=eigh(H)
    return (u*np.sqrt(np.maximum(d,0)))@u.conj().T
def matrix():
    stats=[]
    for v in (1,2):
        N=6
        M=herm(N)
        p=np.array([1.,0,0])+rng.normal(size=(N,3))*[.006,.015,.014]
        if v==2:M=np.kron(M,np.eye(3))
        for t in [.002,.0001,1.e-6]:
            worst=[0]*5
            y=.1*rng.uniform(-1.,1.,3)*np.sqrt(t)
            def reference(s):
                if v==2:
                    J=block_diag(*[rotation(q,s)@frame(q) for q in p])
                    L=block_diag(*[rotation(q+s,y) for q in p])@J
                else:J=L=np.eye(N)
                E=np.sum((p+s)**2+2*(p+s)*y,axis=1)-1
                return np.diag(np.repeat(E,v))-.006*(J.conj().T@M@J),L
            for _ in range(35):
                s=rng.uniform(-.005,.005,3)
                z=rng.normal(size=3); z*=t/norm(z)
                A,J=reference(s)
                B,K=reference(s+z)
                U=g(A,t); V=g(B,t)
                u=J@U@J.conj().T; w=K@V@K.conj().T
                # absolute value via square root and operator order
                idn=np.eye(len(A))
                d=norm(A-B,2)/t
                i1=eigh(t*t*idn+B@B,t*t*idn+A@A,eigvals_only=True)[-1]
                i2=eigh(U,V,eigvals_only=True)[-1]
                err=norm(J-K,2)/t
                i3=eigh(u,w+t*np.eye(len(w)),eigvals_only=True)[-1]
                assert d<10 and i1<2*(1+d*d)+1 and i2<2*np.sqrt(i1)+1.e-7
                assert err<20 and i3<=2*max(i2,err**2)+1.e-5
                # compare to the multiplication by an arbitrary different residual
                Q=herm(len(w))
                base=np.trace(u@Q@u@Q).real
                dom=w+t*np.eye(len(w))
                up=np.trace(dom@Q@dom@Q).real
                i4=base/up
                assert i4<=i3**2+1.e-8
                worst=np.maximum(worst,[d,i1,i2,i3,i4])
            print('polarizations %d t %.3g max shift, square, weight, embedded and quadratic ratios'% (v,t),np.round(worst,5))
def spatial():
    # cyclic analogue. The window is the autocorrelation of a normalized interval.
    N=384
    x=np.arange(N)
    freq=np.where(x>N//2,x-N,x)
    F=np.exp(2j*np.pi*np.outer(x,x)/N)/np.sqrt(N)
    H=F@np.diag(-2*np.cos(2*np.pi*x/N)+.43)@F.conj().T+.018*np.diag(np.cos(6*np.pi*x/N))
    G=g(H,.004)
    D=x[:,None]-x[None,:]
    R=np.abs((D+N//2)%N-N//2)
    phase=np.exp(2j*np.pi*D/N)
    tr=lambda A:np.trace(A).real/N
    V=np.sin(2*np.sin(2*np.pi*x/11)+.7*np.cos(2*np.pi*x/19))
    U=.4*np.cos(6*np.pi*x/N)
    shift=rng.choice(N,45,p=np.arange(1,N+1)/np.arange(1,N+1).sum())
    sample=np.stack([np.roll(U+.2*V,j)-U for j in shift])
    C=sample.T@sample/len(sample)
    diag=np.diag(G).real
    W=root(G)
    for L in [4,15,19,32,66]:
        cutoff=(x<L)/np.sqrt(L)
        density=abs(F@cutoff)**2
        char=(F.conj()@density)*np.sqrt(N)
        expect=(1-R/L).clip(0)
        assert norm(char[D]-expect)<1.e-9
        gloc=G*char[D]
        assert min(eigvalsh(gloc))>0
        Q=sum(np.einsum('ij,i,j->',abs(gloc)**2,v,v) for v in sample)/len(sample)/N
        assert abs(Q-np.mean((abs(G)**2*expect**2*C).sum(axis=1)))<1.e-10
        a=1./L
        shifts=freq[np.abs(freq)*2*np.pi/N<=a]
        GV=G*np.mean([phase**z for z in shifts],axis=0)
        operator=norm(GV,2)
        mask=(R[0]<=L)
        normloc=norm(G[mask][:,mask],2)
        ratios=[]
        for j in [0,12,170]:
            mask=R[j]<=L
            band=norm(G[mask][:,mask],2)
            assert band<4*operator
            ratios.append(np.sum(abs(G[j,mask])**2)/(band*diag[j]))
            assert norm(W[:,mask],2)**2<=band+1.e-10
        assert max(ratios)<=1+1.e-10
        # averaged positive upper envelope on dyadic annuli
        env=np.mean((abs(G)**2*(R<=1)*np.abs(C)).sum(axis=1))
        r=1
        while r<L:
            mask=(R>r)&(R<=min(2*r,L))
            envelope=np.maximum(C*mask,0).max(axis=1)
            env+=envelope.mean()*(abs(G)**2*mask).sum(axis=1).max()
            r*=2
        assert Q<=env
        # factorized positive kernel bound for the local covariance
        cov_block=0.
        for j in x:
            ids=(j+np.arange(L))%N
            cov_block+=norm(C[np.ix_(ids,ids)],2)*np.sum(diag[ids]**2)/L/N
        assert Q<=cov_block+1.e-11
        print('window %d mass, compression ratio, max row ratio, covariance and two bounds'%L,
              np.round([density[shifts%N].sum(),normloc/operator,max(ratios),Q,env,cov_block],6))
def cubes():
    # cube autocorrelation in 3D: one-sided triangular factor in each coordinate
    z=rng.normal(size=(100000,3));z/=norm(z,axis=1)[:,None]
    z*=rng.random(len(z))[:,None]**(1/3)
    lower=(4*np.pi/3)/(2*np.pi)**3*.9**6
    mass=np.mean(np.prod(np.sinc(z/(2*np.pi))**2,axis=1))*(4*np.pi/3)/(2*np.pi)**3
    assert mass>lower>1.e-3
    # u lies in ball radius 1/a, normalized multiplier average there is at least cos(1)
    assert 3*(np.sin(1)-np.cos(1))>np.cos(1)>.5
    print('3D unit cube Fourier mass in unit ball %.7f lower %.7f'%(mass,lower))
if __name__=='__main__':
    matrix();spatial();cubes();print('PASS')
