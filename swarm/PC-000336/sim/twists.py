"""Independent phase sampling of the pitch-three experiment, N=6.
A row of phase averages is a cluster of samples with fixed uniform twist.
Site randomness is independent between clusters. Compare the fixed-twist
study in spaced.py. Full-cell Maxwell kernels are recalculated each time.
"""
import argparse, json, time
from pathlib import Path
import numpy as np
from maxwell import Host, F0, Kernel
from spaced import coarse
from eliminate import Solver
DEFAULT=903360
N=6
A=3
def method(L):
    return 22000000 if L>=8 else 12000000

def tw(L,h,seed=DEFAULT):
    return np.random.default_rng(np.random.SeedSequence([seed,L,h,0])).random(3)
def mark(L,h,j,seed=DEFAULT):
    return np.random.default_rng(np.random.SeedSequence([seed,L,h,1,j])).random(L**3-1)*8
def run(path,L,h,rep,seed=DEFAULT,test=False):
    theta=tw(L,h,seed)
    if path.exists():
        with open(path) as f:
            a=json.loads(next(f))
            assert a['draws']==rep and a['seed']==seed and a['theta']==theta.tolist()
            i=sum(1 for _ in f)
            assert 0<=i<=rep
            if i==rep:return
    t0=time.time()
    host=Host(N)
    K,ordered=coarse(host,A,L,F0,theta)
    solver=Solver(K,verbose=False,max_entries=method(L))
    print('L cluster',L,h,'theta',theta,'q',solver.q,'kernel s',round(time.time()-t0,3),flush=True)
    info=dict(L=L,N=N,P=A*L,A=A,f=F0,order=6,B=host.B,cluster=h,seed=seed,theta=theta.tolist(),
        draws=rep,limit=method(L),asym=K.hermitian,q=solver.q,ordered=ordered)
    if test:
        full=Kernel(host,A*L,theta,F0)
        a=full.a.reshape(5,*([A*L]*3),-1)[:,::A,::A,::A].reshape(K.a.shape)
        err=np.max(abs(a-K.a))
        print('independent twist alias error',err)
        assert err<1.e-10
        pos=A*np.indices((L,)*3).reshape(3,-1).T
    with open(path,'w') as f:
        f.write(json.dumps(info,separators=(',',':'))+'\n')
        for j in range(rep):
            u=mark(L,h,j,seed)
            z=solver.roots(u)
            if test:
                ref=full.roots(pos,u,diagnostic=True)
                assert z.shape==ref.shape and np.allclose(ref,z,rtol=3.e-10,atol=1.e-10)
                print('full dense, max abs root error',np.max(abs(ref-z),initial=0.))
            f.write(json.dumps([j,z.tolist(),solver.maxerr.tolist()],separators=(',',':'))+'\n')
            f.flush()
    print('done L cluster',L,h,'draws',rep,'time s',round(time.time()-t0,3),
          'diagnostics',solver.maxerr,flush=True)

if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('directory',type=Path)
    q.add_argument('jobs',nargs='+',help='sites,start_cluster,stop_cluster,draws (half-open interval)')
    q.add_argument('--test',action='store_true')
    a=q.parse_args()
    a.directory.mkdir(parents=True,exist_ok=True)
    for job in a.jobs:
        L,i,k,rep=map(int,job.split(','))
        for h in range(i,k):
            run(a.directory/('T%02dP%02dJ%02d.jsonl'%(N,A*L,h)),L,h,rep,test=a.test)
