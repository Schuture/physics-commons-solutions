"""Compare the convolutions and the accelerated solve with the dense pencil,
including all four derivatives, the tagged spectral weight and the IPR.
"""
from spaced import coarse,sample
from eliminate import Solver
from maxwell import Host
import time,argparse
import numpy as np

def run(N,A,L,T,seed=339766):
    tic=time.time()
    H=Host(N)
    ker,z=coarse(H,A,L)
    sol=Solver(ker)
    pos=np.indices((L,)*3).reshape(3,-1).T
    print('check N A L T b setup s',N,A,L,T,H.B,round(time.time()-tic,3),flush=True)
    t0=t1=0.
    err=np.zeros(7)
    for j in range(T):
        x=sample(A,L,j,seed)
        tic=time.time()
        u=sol.roots(x,diagnostic=True)
        t1+=time.time()-tic
        tic=time.time()
        v=ker.roots(pos,x,diagnostic=True)
        t0+=time.time()-tic
        assert u.shape==v.shape
        err=np.maximum(err,np.max(abs(u-v),axis=0,initial=0))
        assert np.allclose(u,v,atol=3e-10,rtol=3e-9), (j,u,v)
    print('max abs differences',err)
    print('max diagnostics',sol.maxerr)
    print('average accelerated, direct s',t1/T,t0/T,flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('jobs',nargs='+',help='N,A,L,draws')
    for s in a.parse_args().jobs:run(*map(int,s.split(',')))

