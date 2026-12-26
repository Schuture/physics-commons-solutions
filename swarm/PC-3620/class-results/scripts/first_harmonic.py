"""A one-sided spectral weight and its physical shells for the equal-radius estimate."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import block_diag
from sector_curved import rotation,frame
rng=np.random.default_rng(201679)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));a+=a.conj().T
    return a/norm(a,2)
def matrix(v):
    d=.00045;t=6*d*d
    p=np.array([1.,0,0])+rng.normal(size=(8,3))*[.008,.012,.007]
    q=np.array([-.999,0,.04])+rng.normal(size=(8,3))*[.008,.015,.007]
    pu=p.copy()
    if v==2:
        pu=block_diag(*[frame(x) for x in p]); n=3
    else:
        pu=np.eye(len(p));n=1
    U=herm(v*len(p));W=np.kron(herm(len(p)),np.eye(n))
    ygrid=np.zeros((240,3));ygrid[:,0]=np.linspace(-8*d,8*d,len(ygrid));ygrid[:,1]=.75*ygrid[:,0]
    stats=np.zeros(5)
    levels=d*2**np.arange(10)
    total=0;avg=0
    for y in ygrid:
        V=pu if v==1 else block_diag(*[rotation(x,y) for x in p])@pu
        D=np.diag(np.repeat((p*p+2*p*y).sum(axis=1)-1,v))-d*U
        g,c=eigh(D)
        R=(c/np.sqrt(abs(g)+t))@c.conj().T
        G1=V@R@R@V.conj().T
        G2=pu@R@R@pu.conj().T
        delta=abs(((p+y)**2).sum(axis=1)-1)
        trial=np.searchsorted(levels,delta)
        nod=np.searchsorted(levels,abs(((q+y)**2).sum(axis=1)-1))
        for j in np.unique(trial):
            m=np.repeat(trial==j,n)
            L=levels[j]
            size=norm(G1[m][:,m],2)
            h=(4/L+32*d*d/(L*L*t))
            assert size<=h
            stats[0]=max(stats[0],size/h)
        for j in np.unique(nod):
            m=np.repeat(nod==j,n)
            L=levels[j]
            M=np.repeat(abs((q*q).sum(axis=1)-1)<=40*L,n)
            assert np.all(~m|M)
            exact=norm(W[m]@V@R)**2
            bound=norm(W[M]@V@R)**2
            base=norm(W[M]@pu@R)**2
            assert exact<=bound+1.e-9
            assert bound<=2*base+200*norm(y)**2/t*norm(W[M])**2+1.e-9
            if v==2: stats[1]=max(stats[1],norm(W[M]@(V-pu)@R)**2*t/norm(W[M])**2/norm(y)**2)
        # One-sided calculation on two different spectral matrices
        D2=np.diag(np.repeat(((q+y)**2).sum(axis=1)-1,n))-d*herm(n*len(q))
        g2,c2=eigh(D2)
        R2=(c2/np.sqrt(abs(g2)+t))@c2.conj().T
        z=norm(R2@W@V@R)**2
        total+=z/len(ygrid)
        up=0
        for j in np.unique(nod):
            m=np.repeat(nod==j,n);L=levels[j]
            up+=norm(R2[:,m],2)**2*norm(W[m]@V@R)**2
        assert z<=len(np.unique(nod))*up+1.e-8
        stats[2]=max(stats[2],z/up)
        avg+=G2/len(ygrid)
    jj=np.searchsorted(levels,abs((p*p).sum(axis=1)-1))
    for j in np.unique(jj):
        m=np.repeat(jj==j,n)
        stats[3]=max(stats[3],norm(avg[m][:,m],2)*levels[j]/np.log(2/d))
    assert stats[0]<=1 and stats[1]<3 and stats[3]<100
    print('components %d shell op ratio %.5f embedding %.7g diagonal sum %.5f input ratio %.5f total %.5f'%(v,*stats[:4],total))
def geom():
    N=200000
    # sample the output shell, compare the input selection with cylindrical volume
    for Q in [.25,.7,1.5,2,2.2]:
        for J in [.05,.35]:
            L=.004
            E=rng.uniform(1-L,1+L,N)
            s=rng.uniform(-1,1,N)
            F=E-2*Q*np.sqrt(E)*s+Q*Q
            est=4*np.pi*L*np.mean(np.sqrt(E)*(abs(F-1)<=J))
            assert est<=2*np.pi*L*J/Q*1.04
            print('shell at Q %.2f J %.3g volume ratio %.6g'%(Q,J,est*Q/(2*np.pi*L*J)))
if __name__=='__main__':
    matrix(1);matrix(2);geom();print('PASS')
