"""Independent finite checks for periodic static response and positivity tests.
The collocation/finite-projection models check identities. They are not
infinite-volume simulations of hard inclusions.
"""
import numpy as np
from itertools import product
from numpy.linalg import norm
np.set_printoptions(precision=8,suppress=True)
rng=np.random.default_rng(452941)

def finite():
    # A torus with nine input labels. Center the increments by conditional
    # averages at two different orderings. Lattice derivative is a forward step.
    n=3
    positions=np.array(list(product(range(n),repeat=2)))
    D=np.zeros((2*n*n,n*n))
    for j,x in enumerate(positions):
        for r in range(2):
            y=x.copy();y[r]=(y[r]+1)%n
            D[j*2+r,np.ravel_multi_index(y,(n,n))]=1
            D[j*2+r,j]=-1
    Q=np.linalg.qr(D[:,:-1])[0]
    b=np.tile(np.eye(2),(n*n,1))
    p=.39
    states=np.array(list(product([0,1],repeat=n*n)))
    prob=np.prod(np.where(states,p,1-p),axis=1)
    def calc(w):
        W=np.vstack((w,w)).T.ravel()[:,None]
        F=b-Q@np.linalg.solve(Q.T@(W*Q),Q.T@(W*b))
        return b.T@(W*F)/(n*n),F,W
    def do(st):
        fields=[calc(1+1.85*w) for w in st]
        H=np.stack([a[0] for a in fields])
        mean=np.einsum("i,ijk->jk",prob,H)
        A=n*n*np.einsum('i,ijk,ijl->kl',prob,H-mean,H-mean)
        err=0.
        for order in [np.arange(n*n),rng.permutation(n*n)]:
            last=np.tile(mean,(len(st),1,1))
            tot=np.zeros((2,2)); tot0=np.zeros_like(tot)
            for v in range(n*n):
                j=order[v]
                code=states[:,order[:v+1]]@(1<<np.arange(v+1))
                conditional=np.empty_like(H)
                for i in range(2**(v+1)):
                    a=(code==i)
                    conditional[a]=np.average(H[a],axis=0,weights=prob[a])
                inc=(conditional-last)*(n*n)
                last=conditional
                tot+=np.einsum('i,ijk,ijl->kl',prob,inc,inc)/(n*n)
                # Direct change of one raw bit through the pair of fields.
                swapped=np.arange(len(st))^(1<<(n*n-1-j))
                raw=np.stack([fields[k][1].T@((fields[k][2]-fields[l][2])*fields[l][1]) for k,l in enumerate(swapped)])
                err=max(err,np.max(abs(raw-(n*n)*(H-H[swapped]))))
                raw*=np.where(states[:,j],1-p,p)[:,None,None]
                for i in range(2**(v+1)):
                    a=code==i
                    raw[a]=np.average(raw[a],axis=0,weights=prob[a])
                tot0+=np.einsum('i,ijk,ijl->kl',prob,raw,raw)/(n*n)
            err=max(err,norm(A-tot),norm(A-tot0))
        print('periodic-state variance eig, discrepancy',np.linalg.eigvalsh(A),err)
        assert err<1.e-10
    do(states)
    # One layer per cell, which side is occupied amounts to a cyclic shift.
    do(np.array([((positions[:,0]+x[0])%n==0) for x in states]))

def block(d):
    # Periodic shape insertion. Projection onto gradients with exact zero
    # constant mode. Compare the average applied field with the energy bound.
    side=13 if d==2 else 9
    q=np.array(np.meshgrid(*d*[np.fft.fftfreq(side)],indexing='ij'))
    q=np.moveaxis(q,0,-1)
    sq=(q*q).sum(-1);sq[sq==0]=1
    proj=q[...,None,:]*q[...,:,None]/sq[...,None,None]
    axes=tuple(range(d));period=(side,)*d
    def P(X):return np.fft.ifftn(proj@np.fft.fftn(X,axes=axes),axes=axes).real
    inside=abs(np.indices(period)-side//2).max(axis=0)<=side//5
    basis=np.linalg.qr(rng.normal(size=(d,d)))[0]
    for r in (1.8,4.,.3):
        H=np.diag(np.linspace(.7,1.2,d))
        B=basis@np.diag(np.linspace(r,.75*r,d))@basis.T
        w=np.where(inside[...,None,None],B,H)
        F=np.broadcast_to(np.eye(d),w.shape).copy()
        for j in range(180):
            F-=2/(min(.7,.75*r)+max(1.2,r))*P(w@F)
        Z=F-np.eye(d);Y=w@F-H
        A=F[inside].mean(0)
        energy=(Z.swapaxes(-1,-2)@Y).mean(axes)
        change=Y.mean(axes)/inside.mean()
        s=np.linalg.svd(A,compute_uv=False)[-1]
        err=max(norm(energy),norm(change-(B-H)@A))
        lower=min(.7,.75*r)
        # Testing the inclusion identity along an arbitrary b gives
        # b*H b + (Ab)*B Ab <= b*(B+H) Ab in real part.
        L=A.T@B@A+H
        R=(B+H)@A
        gap=np.linalg.eigvalsh(.5*(R.T+R)-L)[0]
        print('block d, ratio, average field minimum sv, energy gap and identities',
              d,r,s,gap,err)
        assert err<1.e-9 and gap>-1.e-9 and s>=lower/norm(B+H,2)
    # Hölder exponents for mixed differences.
    for r in (1,2,8,20):
        T=np.ones(period)
        bound=1.
        for j in range(r):
            chi=(rng.random(period)<.65).astype(float)
            bound*=np.mean(chi)**(1/(4*r))
            T*=chi
        print('mixed order, final norm, bound',r,np.mean(T*T)**.5,bound)
        assert np.mean(T*T)**.5<=bound+1.e-12

if __name__=='__main__':
    finite()
    for d in (2,3):block(d)
