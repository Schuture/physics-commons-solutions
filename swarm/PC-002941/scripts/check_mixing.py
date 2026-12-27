"""Checks for the local independent input implementation and sign tests.
Use a small periodic square grid for the incidence and path checks.
The near-threshold test uses smooth flat factors, no analytic continuation
through a propagating free pole.
"""
import numpy as np
import itertools
from scipy.special import expit
from scipy.spatial import cKDTree
from dilute import radial_pair,volume
from math import pi
rng=np.random.default_rng(29416400)

def cycle(n=7):
    S=np.indices((n,n)).reshape((2,-1)).T.astype(float)
    S+=rng.uniform(-.06,.06,size=S.shape)
    pairs=cKDTree(S%n,boxsize=n).query_pairs(2.5,output_type='ndarray')
    N=len(pairs)
    ids={tuple(e):i for i,e in enumerate(pairs)}
    col=[]
    for a,b in pairs:
        for c in range(b+1,len(S)):
            if (b,c) in ids and (a,c) in ids:
                t=np.zeros(N,int)
                t[ids[a,b]]=t[ids[b,c]]=1
                t[ids[a,c]]=-1
                col.append(t)
    H=np.stack(col,axis=1)
    B=np.zeros((len(S),N))
    B[pairs[:,0],np.arange(N)]=1.
    B[pairs[:,1],np.arange(N)]=-1.
    print('sites,edges,triangles, incidence error',len(S),N,len(col),abs(B@H).max())
    assert abs(B@H).max()==0
    rank0=np.linalg.matrix_rank(B)
    rank1=np.linalg.matrix_rank(H)
    # Very short periodic cycles can wrap through the boundary on a torus.
    print('global cycle dimension, triangle span, periodic winding deficit',N-rank0,rank1,N-rank0-rank1)
    R=np.linalg.norm((S-n/2+n/2)%n-n/2,axis=1)<1.6
    mask=R[pairs].all(1)
    local=np.linalg.matrix_rank(H[mask])
    exp=np.linalg.matrix_rank(np.delete(B[:,~mask],0,axis=0))+mask.sum()-rank0
    print('projected triangle rank and projected cycle dimension',local,exp)
    assert local==exp
    # Midpoint path from the owner of each unit cube center to
    # the owner of each fine voxel, replacing Lebesgue measure by weights.
    u=(np.indices((n*12,n*12)).reshape(2,-1).T+.5)/12
    v=np.floor(u)+.5
    tree=cKDTree(S%n,boxsize=n)
    path=tree.query(np.stack((v,(v+u)/2,u)))[1]
    F=np.zeros(N);nu=20
    for i,j in zip(path[:-1].ravel(),path[1:].ravel()):
        if i!=j:F[ids[min(i,j),max(i,j)]]+=(1 if i<j else -1)*nu/144
    M=np.bincount(path[-1],minlength=len(S))*nu/144
    f=F+H@rng.random(len(col));f=(f+.5)%1-.5
    err=M+B@f
    print('net count error after circulations',max(abs(err-err.round())))
    assert max(abs(err-err.round()))<1.e-9
    # Geometric bounds for refining a filled loop into triangles
    assert 2+.4<2.5 and 1+2.5/2<2.5 and 2+np.sqrt(3)/4<2.5
def response():
    for d in (2,3):
        u=rng.normal(size=(200000,d))
        u=u/np.linalg.norm(u,axis=1)[:,None]
        w=1-d*u[:,0]**2
        v=2*(d-1)/(d+2)
        print('d, mean axial test, second moment, predicted',d,w.mean(),np.mean(w**2),v)
        assert abs(np.mean(w**2)-v)<.009
        for lam in (7.,-.8):
            for r in (.2,.1):
                A=radial_pair(d,r,lam,5,9)
                t=2.7;h=.0001
                ax,tr=(A(t+h)-A(t-h))/(2*h)
                # conditional derivative for b -> b + s*(1-d*|u.e|^2)
                res=2*(tr-ax)/d*v
                pred=2*(lam/(1+lam/d))**2*v/(volume(d,1)*t**(d+1))
                print('lambda, radius, angular derivative, dipole derivative, ratio',lam,r,res,pred,res/pred)
                assert abs(res/pred-1.)<.04 and res>0
        b=rng.beta(9,9,100000)
        score=8*(1/(1-b)-1/b)
        # integral identity <f'> = <score*f>
        f=lambda b:(2+2*b)**(-d)
        check=np.mean(score*(f(b)-f(.5)))/np.mean(-2*d*f(b)/(2+2*b))
        print('score integration by parts ratio',check)
        assert abs(check-1)<.03
def flat():
    # K=1. The worst scalar and longitudinal denominator on the
    # active side is Q^2-2*t*Q at Q=1+x.
    for m in (0,1,4,8,16):
        x=np.geomspace(1e-5,.9,20000)
        w=expit(1/(1-x)-1/x)
        def test(t):return w**2/((1+x)**2-2*t*(1+x))**(m+1)
        a=test(.5)
        print('order, full threshold max, point of max, maximum below .008',m,a.max(),x[a.argmax()],a[x<.008].max())
        assert np.isfinite(a).all() and a[x<.008].max()<1e-68 and np.all(test(.499)<=a)
    # rare exterior dependence in the L^p mixed-difference envelope
    for q in (3,6,30):
        for s in (1,2,5):
            x=np.arange(1,20001.)
            val=(1+x)**(3*s)*np.exp(-np.sqrt(x)/q)
            mx=(1+6*s*q)**(6*s)
            assert max(val)<=mx
    print('checked tail factors at q = 3,6,30 and s = 1,2,5')
if __name__=='__main__':cycle();response();flat()
