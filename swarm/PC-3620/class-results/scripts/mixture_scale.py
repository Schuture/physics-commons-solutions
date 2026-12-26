"""Quantitative two-scale longitudinal projection estimates in the last scalar mixing step."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from numpy.linalg import norm
from itertools import product
rng=np.random.default_rng(5459)
def P(p):
    n=np.sum(p*p,axis=-1)
    return p[...,None]*p[...,None,:]/np.where(n==0.,1.,n)[...,None,None]
def matrices():
    n=rng.integers(-5,6,size=(2000,3))
    n=n[norm(n,axis=1)>0]
    p=rng.normal(size=n.shape)*np.exp(rng.uniform(-4,5,size=(len(n),1)))
    for k in (4,32,128):
        A=norm(P(k*n+p)-P(n),axis=(1,2))*k/norm(p,axis=1)
        assert max(A)<8
        print('k',k,'shift ratio',max(A))
def compare():
    # Inputs and tests at slow frequencies in [-10,10] e_1, arbitrary polarization.
    # Slow factors shift by 0,+/-1. Fast indices are 0,+/-e_1.
    base=np.array([.21,.37,-.19])
    J=np.arange(-10,11)
    z=np.eye(3)[0]
    H=np.sqrt(1+np.sum((base[None,:]+J[:,None]*z)**2,axis=1))
    tab={0:[(0,.005),(1,.013j),(-1,-.013j)],1:[(0,.024),(1,-.006),(-1,-.006)],-1:[(0,.024),(1,-.006),(-1,-.006)]}
    amp=sum(sum(abs(v) for j,v in a) for a in tab.values())
    slope=sum(sum(abs(j*v) for j,v in a) for a in tab.values())
    assert amp<=.25 and slope<=1
    def calc(k,limit=False):
        total=np.zeros((len(J),len(J),3,3),complex)
        vals={(0,0):np.tile(np.eye(3),(len(J),1,1))}
        for step in range(7):
            new={}
            for (u,v),a in vals.items():
                for nu in tab:
                    for nv,w in tab[nu]:
                        key=(u+nu,v+nv)
                        new[key]=new.get(key,0.)+w*a
            for (u,v),a in new.items():
                j=J+v+k*u
                if not limit or u==0:
                    ok=(j>=min(J))&(j<=max(J))
                    b=np.where(ok)[0]
                    total[j[b]-min(J),b]+=a[b]
                F=P(z*u) if limit and u else P(base[None,:]+j[:,None]*z)
                new[(u,v)]=-F@a
            vals=new
        return (total/H[:,None,None,None]/H[None,:,None,None]).transpose(0,2,1,3).reshape(3*len(J),-1)
    exact=calc(1,True)
    for k in (3,6,10,20,40,80):
        dif=norm(calc(k)-exact,2)
        print('fast k',k,'H1 to H-1 difference %.8g  scaled %.8g'%(dif,dif*k))
        assert dif*k<=100
def sums():
    j=np.arange(1.,300.)
    b=4.**(1-j)
    x=(8*(j-1)*(2*j+1)+2*(1+j))*b
    print('conservative summation',x.sum())
    assert x.sum()<100
    for h in [30000.,50000.,1.e6]:
        # log of 1e10 K beta / tau, with delta >= M^(-1/4)
        a=10*np.log(10)+1601+1421+12*np.log(h)-h/4+8*np.log(10)
        assert a<-500
    for h in [1.e5,1.e6]:
        assert 1.e9*np.exp(-h/4*.30)<1.e-8
    print('derivative margins PASS')
if __name__=='__main__':
    matrices();compare();sums()
    print('PASS')
