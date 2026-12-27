"""Numerical checks on the conditional average and electric collar estimate."""
import numpy as np
import scipy.linalg as la
from math import log,log2,exp,ceil,pi
rng=np.random.default_rng(101019)
def finite():
    # Rank-deficient positive response of a group of cells.
    largest=0
    for _ in range(60):
        n=13
        B=rng.normal(size=(n,n));B=(B+B.T)/2
        V=np.diag(rng.uniform(0.01,1.,n))
        V[8:]=0
        G=la.inv(B)
        K=V@G@V
        e=la.eigvalsh(K[:8,:8])
        for t in rng.uniform(-.5,1.2,8):
            a=V@la.solve(B-t*(V@V),V)
            b=la.solve(np.eye(n)-t*K,K)
            err=la.norm(a-b)/max(1,la.norm(a))
            largest=max(largest,err)
            assert np.isclose(la.norm(a,2),1/min(abs(t-1/e)),rtol=1e-8)
        for t in 1/e:
            assert min(abs(la.eigvalsh(B-t*V@V)))<1e-10
    print('conditional inverse identity worst relative error',largest)
    # Union bound on exceptional interval lengths in a cube.
    d=4
    H=np.diag(np.linspace(.1,.9,d))+.08*rng.normal(size=(d,d))
    H=(H+H.T)/2
    a=H-np.eye(d)*rng.uniform(size=(20000,d))[:,None,:]
    w=np.min(abs(np.linalg.eigvalsh(a)),axis=1)
    for t in [500,250,125]: assert np.mean(w<1/t)<2*d*d/t
    print('sampled tails vs bound for three thresholds',
          [(t,np.mean(w<1/t),2*d*d/t) for t in [500,250,125]])
def chain():
    # Staggered derivative and electric-only mass. Resample both child shells.
    def pencil(e,f):
        P=len(e)
        c=np.eye(P)-np.roll(np.eye(P),1,axis=1)
        return np.block([[-f*np.eye(P),c], [c.T,-f*np.diag(e)]])
    r=6
    R=2*r+8
    n=2*R+1
    m=2*r+1
    worst=0
    for rep in range(100):
        f=rng.uniform(.25,1.7)
        e=1+rng.uniform(size=n)
        G=la.inv(pencil(e,f))
        X=[];inds=[]
        S=[]
        for p in (0,R-2):
            d=np.arange(-r,r+1)
            loc=(d+p)%n
            b=e[loc]
            j=abs(d)>=r-3
            b[j]=1+rng.uniform(size=j.sum())
            L=la.inv(pencil(b,f))
            X.append(la.norm(L[[r,r+m]][:,np.tile(j,2)],2))
            inds.append([p,p+n])
            S.extend((loc[j]+n).tolist())
        value=la.norm(G[np.ix_(*inds)],2)
        bd=X[0]*X[1]*la.norm(G[np.ix_(S,S)],2)*(8+1/f+2*f)**2
        assert value<bd
        worst=max(worst,value/bd)
    print('finite staggered chain electric reduction, largest ratio',worst)
def constants():
    maxcost=0
    for a in [31,32,53,100,1000,10000,100000]:
        K=2**a;u=a*log(2)
        for F in [1,2**(a-1),2**a]:
            if F>K//16:continue
            d_exp=a-int(log2(F))
            lo_r=10*log(2)+log(u)+d_exp*log(2)
            rmax=lo_r+.0001
            assert rmax<2*u
            assert 1024*u<1025*u
            assert log(54)+6*u+3*u-1024*u< -900*u
            assert log(1e11*2)+8*u+5*u+6*rmax<28*u
            assert log(2)+14*u-450*u<-400*u
            assert u/2-256*u+.1<=-254*u
            total=0
            for j in range(1,120):
                lR=rmax+(j+1)*log(2)
                # n up to 54 M r_j^3 fresh parameters. Pole count 10^6 F^3 r_j^3.
                ld=log(2*54e6)+8*u+3*u+6*lR+u
                assert ld<14*u+6*lR
                cost=3*log(3)+3*lR+log(32)+1.5*u+log(2)+ld/2
                assert cost<25*u+j*6*log(2)
                total+=cost*2.**(-j)
            assert total<27*u
            maxcost=max(maxcost,total/u)
            assert 200/2050>1/16
    assert (16-3-.5)>10 and 9*256<4096
    print('loss per log K, worst through 119 doubled scales',maxcost)
    for a in np.geomspace(1.e-10,16,1000):
        assert 5+1/a+16*a<=32*max(1,a,1/a)
    print('exponential and local field constants passed')
if __name__=='__main__':
    finite();chain();constants()
